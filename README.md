# Divisor Sum Sprint: Fastest Python

[![make.fun competition](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/bigmaster959-new/divisor-sprint/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/bigmaster959-new/divisor-sprint/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Exact divisor sums sigma(X) for up to 128 integers below 2^62, in pure
Python 3.13 standard library.

How it stays fast:

- Prime factors up to 5000 are stripped with batched gcds against block
  primorials — one gcd clears most numbers, blocks localise the rest —
  instead of hundreds of trial divisions per number.
- Squares and cubes are recognised directly, so prime powers never reach
  the splitter.
- Primality is deterministic Miller-Rabin with the fewest bases that are
  proven for the size at hand (3 bases below 4.76e9, the 7-base set that
  decides every number below 2^64 above that), so pseudoprimes and
  Carmichael numbers are still split.
- Composites are split by Brent's Pollard rho with gcd batching and a
  polynomial constant varied per number. A short rho budget runs first;
  only a stubborn large cofactor earns a Pollard p-1 stage (a single
  C-level `pow`) before rho resumes from where it paused.
- Duplicate inputs are answered from a cache, and sigma is assembled from
  prime exponents with exact integer arithmetic throughout.

Run `python3 -P -s main.py`; it reads the sole `/input/<id>.in` file
(`MAKEFUN_INPUT_DIR` overrides the directory for local grading) and writes
one answer per line to `/output/<id>.out`.
