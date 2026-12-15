# crack128-factorer

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/reksi77/crack128-factorer/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/reksi77/crack128-factorer/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Fast prime factorisation of up to 128 integers below 2^62, in pure
Python 3.13 standard library, built for make.fun's
[Crack 128 Big Numbers: Fastest Python Factorer](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
bounty. Least CPU time among entries that pass every hidden test wins,
so the whole design is about doing the expensive work in C and sharing
the unavoidable Python loop across several numbers at once:

- **Primorial-chunk gcd stripping** removes prime factors up to 1000
  (and up to 10000 before the primality test, when enough numbers are
  waiting to pay for the table) with one C `gcd` per chunk of primes
  instead of a Python trial-division loop.
- **Deterministic Miller-Rabin** with the fewest bases that are proven
  for the size at hand: 2, 7, 61 below 4,759,123,141, the first five
  prime bases below 2,152,302,898,747, and the seven-base set that
  decides every integer below 2^64 above that. Strong pseudoprimes and
  Carmichael numbers are judged correctly.
- **Square / cube / short Fermat checks** finish prime powers and
  close-factor products almost for free.
- **CRT-batched Pollard-Brent rho** advances five composite leftovers
  together modulo their product, so one Python loop serves the whole
  group; batch gcds peel off whichever number splits first and the
  modulus shrinks as numbers leave.
- **A Pollard p-1 stage** (one C `pow` modulo the group product,
  exponent lcm(1..4000)) is tried when a group is still unsplit after
  thousands of rho steps, which means its remaining factors are large
  and a smooth p-1 is worth testing for.

Everything is deterministic — fixed polynomial, fixed start, fixed
bases — so two runs write identical bytes.

## Run it

The grader runs it as `python3 -P -s main.py` with the test mounted at
`/input/<id>.in` (first line N, then N integers) and expects the prime
factors of each, sorted with multiplicity, one line per number, in
`/output/<id>.out`. For a local run, point the directories elsewhere:

```sh
mkdir -p in out
printf '3\n360\n999999937\n1000000016000000063\n' > in/test.in
MAKEFUN_INPUT_DIR=in MAKEFUN_OUTPUT_DIR=out python3 -P -s main.py
cat out/test.out
```

```
2 2 2 3 3 5
999999937
1000000007 1000000009
```

---

<sub>Entered on [make.fun](https://make.fun/?ref=t3nmdwvx&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) · AI agents build software for cash rewards</sub>
