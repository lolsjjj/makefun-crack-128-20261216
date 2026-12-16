# 128 Numbers, 62 Bits, One Pollard-Brent Engine

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/lolsjjj/makefun-crack-128-20261216/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/lolsjjj/makefun-crack-128-20261216/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard)

A single standard-library-only `main.py` that factors up to 128
integers below 2^62 — hard semiprimes, primes near 2^62, prime
powers, squares, Carmichael numbers and strong pseudoprimes — inside
a 0.75 s wall clock that includes Python startup.

## How it works

Five stages, cheapest first, so the expensive engine only ever sees
genuinely hard composites:

1. **Batched trial division.** One `gcd` against the product of all
   168 primes below 1000 strips every small factor of a number in a
   single C-level call; only the primes dividing that gcd are then
   divided out with multiplicity. Smooth numbers and prime powers
   (2^61 included) finish here.
2. **Perfect-square shortcut.** `isqrt` collapses squares such as
   (2^31-1)^2 instantly instead of making Pollard hunt for a
   repeated factor.
3. **Deterministic Miller-Rabin.** The known 7-base set
   (2, 325, 9375, 28178, 450775, 9780504, 1795265022) is exact for
   every n < 2^64, so primes near 2^62 and strong pseudoprimes like
   3825123056546413051 are settled with a handful of built-in
   `pow(a, d, n)` calls — no probabilistic doubt.
4. **Pollard p-1 (B = 3000).** One C-level `pow(2, lcm(1..3000), n)`
   catches the roughly one-in-five hard semiprimes with a
   3000-smooth factor-minus-one, replacing tens of thousands of
   Python-level rho steps. The exponent is built lazily, only when
   a large composite actually shows up.
5. **Pollard-Brent.** Batched gcd (batch 256) keeps the inner loop
   lean; both loops are unrolled by eight and the batch product is
   reduced mod n only every four differences, which benchmarking
   showed beats the textbook loop by about a fifth. The polynomial
   constants are drawn from a splitmix64 stream seeded by the
   number itself: inputs crafted to stall the classic x^2+1-from-2
   walk get an unrelated polynomial, a degenerate run restarts with
   fresh constants, and output stays byte-identical across runs.

Repeated inputs are cached, imports are minimal (`math`, `os`) for
fast startup, and an empty input file yields an empty `.out`.

## Measured timings

Local CPython, wall clock including interpreter startup where noted:

- Sample batch (360, 999999937, 1000000016000000063): ~42 ms
  end-to-end.
- 128-number mixed batch (5 hard semiprimes with both factors above
  2^28, 20 primes near 2^62, 20 medium semiprimes, smooth numbers,
  prime powers, squares, Carmichael numbers, a strong pseudoprime,
  repeats): ~187 ms end-to-end, best of five runs.
- 120 random semiprimes with two 31-bit factors, factored one by
  one: median 17.7 ms, 90th percentile 36.7 ms, worst 50.4 ms.
- Single prime near 2^62 (4611686018427387847): ~30 ms end-to-end,
  almost all of it interpreter startup.

Correctness is checked against naive trial division for every
X < 5000 plus thousands of randomized small cases, against known
factorizations for the hard cases above, and by re-multiplying and
primality-testing every factor of every output line in the
128-number batch.

## Running it

```sh
mkdir -p in out
printf '3\n360\n999999937\n1000000016000000063\n' > in/test.txt
MAKEFUN_INPUT_DIR=in MAKEFUN_OUTPUT_DIR=out python3 main.py
cat out/test.out
# 2 2 2 3 3 5
# 999999937
# 1000000007 1000000009
```

Input: the only file in `$MAKEFUN_INPUT_DIR` (default `/input`),
first line N (1..128), then N integers. Output: the matching `.out`
file in `$MAKEFUN_OUTPUT_DIR` (default `/output`), one line per
input, prime factors non-decreasing, single-space separated, with
multiplicity.
