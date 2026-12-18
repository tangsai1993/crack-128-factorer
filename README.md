# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun bounty](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/tangsai1993/crack-128-factorer/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/tangsai1993/crack-128-factorer/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Pure-Python (standard library only) batch factorer for up to 128 integers
below 2^62, entered in the make.fun bounty above.

## How it works

- Strip prime factors up to 1000 with one `math.gcd` against their primorial.
- Deterministic Miller-Rabin for < 2^64 and perfect-power detection.
- Hard composites are split in groups of four through their product modulus
  (CRT projection): Pollard p-1 stage 1 + stage 2 with batched gcd checks,
  shrinking the modulus as members split.
- Whatever p-1 leaves goes to Brent's Pollard rho with batched gcd.

## Usage

```
python3 main.py            # reads /input/*.in, writes /output/*.out,
                           # or stdin -> stdout when no /input files
python3 main.py in.txt out.txt
```

Input: line 1 is N, followed by N integers. Output: N lines, each listing
the prime factors in non-decreasing order separated by single spaces.
