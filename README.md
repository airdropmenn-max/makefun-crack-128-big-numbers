# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun competition](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/c/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/airdropmenn-max/makefun-crack-128-big-numbers/rank.svg)](https://make.fun/c/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/airdropmenn-max/makefun-crack-128-big-numbers/reward.svg)](https://make.fun/c/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Entry for the make.fun bounty
[Crack 128 Big Numbers: Fastest Python Factorer](https://make.fun/c/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb):
factor batches of up to 128 integers below 2^62 into primes in pure
Python 3.13 (standard library only), least CPU time wins.

`main.py` reads the single `.in` file from `MAKEFUN_INPUT_DIR`
(fallback `/input`) and writes the matching `.out` file to
`MAKEFUN_OUTPUT_DIR` (fallback `/output`), one line of prime factors
in non-decreasing order per input number.

## How it is fast

- Factors of two are stripped by trailing-zero count.
- One gcd against the primorial of the odd primes up to 1000 finds every
  distinct small factor at once; chunked gcds then locate them, instead
  of 167 separate trial divisions per number.
- Deterministic Miller-Rabin, tiered by size (the seven-base set proven
  below 2^64 at the top tier), decides primality of the remaining
  cofactor, so strong pseudoprimes and Carmichael numbers are exact.
- An exact integer square root splits prime squares instantly.
- Hard semiprimes fall to Pollard's rho with Brent cycle search and a
  gcd batched every 128 steps. Once rho has spent a few thousand steps,
  a Pollard p-1 stage with exponent lcm(1..1000) runs once through the
  C built-in `pow`, catching factors whose p-1 is 1000-smooth long
  before rho would collide; rho then resumes where it left off.
- Duplicate inputs are answered from a cache.

## Local results

Public examples (ex1-brief, ex2-edges, p1-practice, p2-full) match the
reference outputs exactly, at roughly 44-86 ms wall time per case
including Python startup on the build machine, against a 750 ms cap.
Correctness was also stress-checked against a trial-division oracle for
all numbers below 5000, on published strong pseudoprimes and Carmichael
numbers, prime powers, squares of large primes, numbers at the 2^62
boundary, and randomized batches shaped like the hidden-test mix.
