#!/usr/bin/env python3
"""Factor up to 128 integers below 2^62 into sorted prime factors.

Usage: python3 main.py < input.txt
Input:  line 1 is N, then N integers (whitespace separated).
Output: N lines, prime factors of each integer in non-decreasing order.
When MAKEFUN_INPUT_DIR / MAKEFUN_OUTPUT_DIR are set, every *.in file in the
input directory is factored into the matching *.out file instead.
"""
import os
import sys
from math import gcd
from random import randrange

SMALL = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61,
         67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137,
         139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199,
         211, 223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277,
         281, 283, 293, 307, 311, 313, 317, 331, 337, 347, 349, 353, 359,
         367, 373, 379, 383, 389, 397, 401, 409, 419, 421, 431, 433, 439,
         443, 449, 457, 461, 463, 467, 479, 487, 491, 499, 503, 509, 521,
         523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601, 607,
         613, 617, 619, 631, 641, 643, 647, 653, 659, 661, 673, 677, 683,
         691, 701, 709, 719, 727, 733, 739, 743, 751, 757, 761, 769, 773,
         787, 797, 809, 811, 821, 823, 827, 829, 839, 853, 857, 859, 863,
         877, 881, 883, 887, 907, 911, 919, 929, 937, 941, 947, 953, 967,
         971, 977, 983, 991, 997]
# Deterministic Miller-Rabin bases for n < 2^64.
BASES = [2, 325, 9375, 28178, 450775, 9780504, 1795265022]


def is_prime(n):
    if n < 2:
        return False
    for p in SMALL[:25]:
        if n % p == 0:
            return n == p
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in BASES:
        if a % n == 0:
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


def pollard(n):
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    while True:
        y = randrange(1, n)
        c = randrange(1, n)
        m = 256
        g = r = q = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                steps = m if r - k > m else r - k
                for _ in range(steps):
                    y = (y * y + c) % n
                    diff = x - y
                    if diff:
                        q = q * diff % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if g != n:
            return g


def split(n, out):
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    d = pollard(n)
    split(d, out)
    split(n // d, out)


def factor_line(n):
    if n < 2:
        return str(n)
    out = []
    for p in SMALL[:25]:
        if p * p > n:
            break
        while n % p == 0:
            out.append(p)
            n //= p
    if n > 1:
        split(n, out)
    out.sort()
    return " ".join(map(str, out))


def solve(text):
    nums = list(map(int, text.split()))
    if not nums:
        return ""
    count = nums[0]
    values = nums[1:1 + count] if len(nums) > count else nums
    return "\n".join(factor_line(v) for v in values) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR")
    if in_dir and os.path.isdir(in_dir):
        names = [f for f in sorted(os.listdir(in_dir)) if f.endswith(".in")]
        if names:
            os.makedirs(out_dir or "/output", exist_ok=True)
            for name in names:
                with open(os.path.join(in_dir, name)) as fh:
                    result = solve(fh.read())
                target = os.path.join(out_dir or "/output", name[:-3] + ".out")
                with open(target, "w") as fh:
                    fh.write(result)
            return
    sys.stdout.write(solve(sys.stdin.read()))


if __name__ == "__main__":
    main()
