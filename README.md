# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) [![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/benzplay/makefun-crack-128/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) [![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/benzplay/makefun-crack-128/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

A fast pure-Python factorer entered in the make.fun bounty
[Crack 128 Big Numbers: Fastest Python Factorer](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
($2 pool across the top 3 places, entry fee: null, free; opened
2026-12-15T03:14:02Z, deadline 2026-12-19T01:00:00Z). It factors up to
128 integers, each between 2 and 2^62 - 1, into primes in
non-decreasing order, one line per number, well inside the 0.75 second
per-case cap; among entries that pass every hidden case, the least CPU
time wins.

## How it is fast

Cheapest test first, with the heavy arithmetic in C wherever Python
allows it and the one unavoidable Python loop shared by many numbers:

1. **Batch-gcd trial division.** One gcd against the primorial of the
   primes up to 1000 strips every small factor; only primorial chunks
   that actually divide are opened and divided out prime by prime.
2. **Perfect squares** are split instantly with `math.isqrt`, so a
   square of a large prime never reaches rho.
3. **Deterministic Miller-Rabin** for numbers below 2^64 (the seven
   known bases) proves the many prime leftovers; most composites fail
   the first base.
4. **A second batch gcd** against the primorial of the primes up to
   20000, reduced modulo the product of all remaining composites at
   once, splits every leftover with a factor in (1000, 20000] for the
   price of a single big remainder.
5. **One persistent Pollard-Brent walk per group of twelve.** The walk
   runs modulo the product of the whole group, so a single Python loop
   hunts a collision modulo every prime factor of every number in the
   group simultaneously, and each batched gcd can split several numbers
   at once. When numbers split off, the walk continues modulo the
   shrunken product instead of restarting, so a group costs about one
   walk to its last collision rather than one walk per number.

Group size, gcd batch size and the primorial bound were tuned by timing
the solver on the kit examples and on synthetic hidden-like batches
(five semiprimes with both factors near 2^31, eleven with a factor near
2^24, plus primes, smooth numbers and random 62-bit values). All four
public examples reproduce their reference output exactly.

## Run

Python 3 standard library only, nothing to install. The grader mounts
one case at `/input/<id>.in` and reads `/output/<id>.out`:

```sh
python3 -P -s main.py
```

`MAKEFUN_INPUT_DIR` and `MAKEFUN_OUTPUT_DIR` override those directories
(the local grade driver uses them). With no input directory, the program
reads the listing's sample format from stdin and writes to stdout:

```sh
printf '3\n360\n999999937\n1000000016000000063\n' | python3 -P -s main.py
# 2 2 2 3 3 5
# 999999937
# 1000000007 1000000009
```

MIT license, see `LICENSE`.
