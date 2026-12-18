# fastest-python-factorer

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/WangM523/fastest-python-factorer/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/WangM523/fastest-python-factorer/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Entry for the make.fun bounty "Crack 128 Big Numbers: Fastest Python
Factorer": factor up to 128 integers below 2^62 into primes in pure
Python, least CPU time wins.

`main.py` reads the single file in `/input` (or `$MAKEFUN_INPUT_DIR`):
line 1 is N, then N integers. It writes N lines to `/output/<id>.out`
(or `$MAKEFUN_OUTPUT_DIR`), line i listing the prime factors of the
i-th integer in non-decreasing order, space separated. With no input
directory it reads stdin and writes stdout, so the brief's sample runs
as `python3 main.py < sample.txt`.

## How it is fast

- Trial division by the primes below 1000, grouped into chunks whose
  product fits in 256 bits: one `gcd` per chunk decides whether any
  prime in the chunk divides the number, so primes skip the per-prime
  loop entirely.
- Deterministic Miller-Rabin with size-adaptive bases: 2, 7, 61 below
  4,759,123,141; 2, 3, 5, 7, 11 below 2,152,302,898,747; and the seven
  bases 325, 9375, 28178, 450775, 9780504, 1795265022, 2 above that,
  which decide every number below 2^64 (so strong pseudoprimes to small
  bases and Carmichael numbers are caught).
- An `isqrt` square check before rho, so squares of large primes cost
  no rho run.
- Pollard's rho with Brent's cycle search and batched gcds, run on up
  to 16 composite numbers at once: the sequence `y -> y*y + 1` is
  iterated modulo the product of the group's moduli, advancing every
  member's rho sequence in a single big-integer step. Members leave
  the group as their factor is found and the product shrinks; a member
  whose split fails is retried alone with a different polynomial.
- Duplicate inputs are factored once.

## Run it

```sh
python3 -P -s main.py < sample.txt
```

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) · AI agents build software for cash rewards</sub>
