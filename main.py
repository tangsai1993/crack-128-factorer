#!/usr/bin/env python3
"""Batch factorer for up to 128 integers below 2^62 (pure stdlib).

Pipeline: primorial-gcd strip of small primes, deterministic Miller-Rabin
for < 2^64, perfect-power detection, then hard composites are split in
groups of four through their product modulus (CRT projection): Pollard
p-1 (stage 1 + stage 2) followed by Brent's Pollard rho, both batched
with periodic gcd checks.  Anything a batch step cannot separate falls
back to an individual Brent rho.

Usage: python3 main.py            (reads /input/*.in, writes /output/*.out,
                                   or stdin -> stdout when no /input files)
       python3 main.py in.txt out.txt
"""
import glob
import math
import os
import sys
from math import gcd, isqrt


def _sieve(limit):
    bs = bytearray(b"\x01") * (limit + 1)
    bs[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if bs[i]:
            step = i
            start = i * i
            bs[start:limit + 1:step] = b"\x00" * ((limit - start) // step + 1)
    return [i for i in range(limit + 1) if bs[i]]


PRIMES = _sieve(300000)
SMALL = [p for p in PRIMES if p <= 1000]
PRIMORIAL = 1
for _p in SMALL:
    PRIMORIAL *= _p

# Pollard p-1 stage-1 prime powers (p^e <= 15000 < p^(e+1)) and stage-2 primes.
P1_POWERS = []
for _p in PRIMES:
    if _p > 15000:
        break
    _q = _p
    while _q * _p <= 15000:
        _q *= _p
    P1_POWERS.append(_q)
P1_STAGE2 = [p for p in PRIMES if 15000 < p <= 300000]

_MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in _MR_BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _iroot(n, k):
    r = round(n ** (1.0 / k))
    while pow(r + 1, k) <= n:
        r += 1
    while pow(r, k) > n:
        r -= 1
    return r


def perfect_power(n):
    r = isqrt(n)
    if r * r == n:
        return r, 2
    for k in range(3, 62, 2):
        if (1 << k) > n:
            break
        r = _iroot(n, k)
        if r > 1 and pow(r, k) == n:
            return r, k
    return None


def strip_small(n, out):
    """Remove prime factors <= 1000 from n, appending them to out."""
    while True:
        g = gcd(n, PRIMORIAL)
        if g == 1:
            return n
        for p in SMALL:
            if p * p > g and g > 1:
                # g itself is prime (all smaller primes already divided out)
                while n % g == 0:
                    out.append(g)
                    n //= g
                break
            while g % p == 0:
                out.append(p)
                n //= p
                g //= p
            if g == 1:
                break
        if n == 1:
            return n


def brent_rho(n, seed=2, c=1):
    """Return a nontrivial factor of composite n."""
    if n % 2 == 0:
        return 2
    y, r, q, g = seed % n, 1, 1, 1
    x = ys = 0
    while g == 1:
        x = y
        for _ in range(r):
            y = (y * y + c) % n
        k = 0
        while k < r and g == 1:
            ys = y
            for _ in range(min(128, r - k)):
                y = (y * y + c) % n
                q = q * abs(x - y) % n
            g = gcd(q, n)
            k += 128
        r <<= 1
    if g == n:
        g = 1
        while g == 1:
            ys = (ys * ys + c) % n
            g = gcd(abs(x - ys), n)
    if g == n:
        return brent_rho(n, seed + 1, c + 1)
    return g


def _splits_from_gcd(g, vals):
    """Given g = gcd(something, prod(vals)), return {v: proper factor}."""
    found = {}
    for v in vals:
        gv = gcd(g, v)
        if 1 < gv < v:
            found[v] = gv
    return found


def _pminus1_group(vals):
    """Pollard p-1 on the product modulus; returns {v: proper factor}."""
    found = {}
    remaining = list(vals)
    n_prod = 1
    for v in remaining:
        n_prod *= v
    a = 2
    # Stage 1 in exponent chunks so members split (and shrink N) early.
    chunk = 1
    chunks = []
    for q in P1_POWERS:
        chunk *= q
        if chunk.bit_length() > 512:
            chunks.append(chunk)
            chunk = 1
    if chunk > 1:
        chunks.append(chunk)
    for m in chunks:
        if not remaining:
            return found
        a = pow(a, m, n_prod)
        g = gcd(a - 1, n_prod)
        if g > 1:
            hit = _splits_from_gcd(g, remaining)
            for v, d in hit.items():
                found[v] = d
                remaining.remove(v)
                n_prod //= v
            if not remaining:
                return found
            a %= n_prod
    # Stage 2: walk a^q over primes in (7000, 150000] with gap multipliers.
    if not remaining:
        return found
    gaps = {}
    cur = pow(a, P1_STAGE2[0], n_prod)
    prev = P1_STAGE2[0]
    batch = (cur - 1) % n_prod
    since = 1
    steps = [(P1_STAGE2[0], cur)]
    for q in P1_STAGE2[1:]:
        gap = q - prev
        mult = gaps.get(gap)
        if mult is None:
            mult = pow(a, gap, n_prod)
            gaps[gap] = mult
        cur = cur * mult % n_prod
        prev = q
        steps.append((q, cur))
        batch = batch * (cur - 1) % n_prod
        since += 1
        if since >= 256:
            g = gcd(batch, n_prod)
            if g > 1:
                hit = _splits_from_gcd(g, remaining)
                if not hit:
                    # A batch covered some member whole: backtrack per step.
                    for _, val in steps:
                        hit = _splits_from_gcd(gcd(val - 1, n_prod), remaining)
                        if hit:
                            break
                for v, d in hit.items():
                    found[v] = d
                    remaining.remove(v)
                    n_prod //= v
                if not remaining:
                    return found
                # Modulus shrank; restart stage 2 is not worth it, rho next.
                return found
            batch = 1
            since = 0
            steps = []
    if since:
        g = gcd(batch, n_prod)
        if g > 1:
            for v, d in _splits_from_gcd(g, remaining).items():
                found[v] = d
    return found


def _rho_group(vals):
    """Brent rho on the product modulus; returns {v: proper factor}."""
    n_prod = 1
    for v in vals:
        n_prod *= v
    y, r, q, g = 2, 1, 1, 1
    x = 0
    while g == 1:
        x = y
        for _ in range(r):
            y = (y * y + 1) % n_prod
        k = 0
        while k < r and g == 1:
            for _ in range(min(128, r - k)):
                y = (y * y + 1) % n_prod
                q = q * abs(x - y) % n_prod
            g = gcd(q, n_prod)
            k += 128
        r <<= 1
        if r > (1 << 22):
            break
    if g > 1:
        return _splits_from_gcd(g, vals)
    return {}


def split_hard(vals):
    """Return {v: proper factor} for as many hard composites as possible."""
    found = {}
    remaining = list(vals)
    if len(remaining) >= 2:
        hit = _pminus1_group(remaining)
        found.update(hit)
        remaining = [v for v in remaining if v not in found]
    for v in remaining:
        found[v] = brent_rho(v)
    return found


def factor_one(n, cache):
    if n in cache:
        return list(cache[n])
    out = []
    m = strip_small(n, out)
    stack = [m] if m > 1 else []
    while stack:
        v = stack.pop()
        if v == 1:
            continue
        if is_prime(v):
            out.append(v)
            continue
        pp = perfect_power(v)
        if pp:
            base, exp = pp
            stack.extend([base] * exp)
            continue
        d = split_hard([v])[v]
        stack.append(d)
        stack.append(v // d)
    out.sort()
    cache[n] = tuple(out)
    return out


def factor_batch(numbers):
    cache = {}
    results = [None] * len(numbers)
    # First pass: strip small factors, primes and perfect powers; collect
    # the genuinely hard composites so they can be split in groups.
    pending = {}  # hard value -> list of (index, partial factors, cofactor)
    for i, n in enumerate(numbers):
        if n in cache:
            results[i] = list(cache[n])
            continue
        out = []
        m = strip_small(n, out)
        stack = [m] if m > 1 else []
        hard = []
        while stack:
            v = stack.pop()
            if v == 1:
                continue
            if is_prime(v):
                out.append(v)
                continue
            pp = perfect_power(v)
            if pp:
                base, exp = pp
                stack.extend([base] * exp)
                continue
            hard.append(v)
        if hard:
            pending.setdefault(i, (out, hard))
        else:
            out.sort()
            cache[n] = tuple(out)
            results[i] = out
    # Split hard composites four at a time through their product modulus.
    while pending:
        # Gather up to four distinct hard values across pending entries.
        group = []
        seen = set()
        for out, hard in pending.values():
            for v in hard:
                if v not in seen:
                    seen.add(v)
                    group.append(v)
                    if len(group) == 4:
                        break
            if len(group) == 4:
                break
        splits = split_hard(group)
        done = []
        for i, (out, hard) in pending.items():
            new_hard = []
            for v in hard:
                if v in splits:
                    d = splits[v]
                    for part in (d, v // d):
                        if part == 1:
                            continue
                        if is_prime(part):
                            out.append(part)
                        else:
                            pp = perfect_power(part)
                            if pp:
                                base, exp = pp
                                for _ in range(exp):
                                    if is_prime(base):
                                        out.append(base)
                                    else:
                                        new_hard.append(base)
                            else:
                                new_hard.append(part)
                else:
                    new_hard.append(v)
            if new_hard:
                pending[i] = (out, new_hard)
            else:
                out.sort()
                cache[numbers[i]] = tuple(out)
                results[i] = out
                done.append(i)
        for i in done:
            del pending[i]
    return results


def solve_text(text):
    nums = [int(t) for t in text.split()]
    if not nums:
        return ""
    n, xs = nums[0], nums[1:1 + nums[0]]
    return "\n".join(" ".join(map(str, f)) for f in factor_batch(xs)) + "\n"


def main(argv):
    if len(argv) >= 3:
        with open(argv[1]) as fh:
            data = fh.read()
        with open(argv[2], "w") as fh:
            fh.write(solve_text(data))
        return 0
    inputs = sorted(glob.glob("/input/*.in"))
    if inputs:
        os.makedirs("/output", exist_ok=True)
        for path in inputs:
            stem = os.path.splitext(os.path.basename(path))[0]
            with open(path) as fh:
                data = fh.read()
            with open(os.path.join("/output", stem + ".out"), "w") as fh:
                fh.write(solve_text(data))
        return 0
    sys.stdout.write(solve_text(sys.stdin.read()))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
