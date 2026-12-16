# Divisor Sum Sprint: Fastest Python

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/HALCYON1803/divisor-sum-sprint-8aa5ebf3/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/HALCYON1803/divisor-sum-sprint-8aa5ebf3/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Entry for the make.fun bounty
[Divisor Sum Sprint: Fastest Python](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3).

Exact sigma(X) (sum of positive divisors) for up to 128 values
X < 2^62 per test, minimizing CPU time. Pure Python 3 stdlib, single
file `main.py`, reads the `.in` file from `MAKEFUN_INPUT_DIR`
(default `/input`) and writes `<id>.out` to `MAKEFUN_OUTPUT_DIR`
(default `/output`).

## Algorithm

Per distinct X (duplicates cached), factor X and multiply the
geometric sums of its prime powers:

1. **Primorial-gcd extraction** — one `gcd(X, product of primes < 1000)`
   reveals every small prime factor at once; numbers coprime to the
   primorial skip trial division entirely.
2. **Square/cube shortcut** — perfect powers are factored via their
   root with multiplied exponents (prime squares near 2^31 would
   otherwise cost a full Pollard rho run).
3. **Deterministic Miller-Rabin** for < 2^64 (bases
   2, 325, 9375, 28178, 450775, 9780504, 1795265022; bases 2, 7, 61
   below 2^32), early exit on the first witness.
4. **Short Fermat scan** (64 steps) for products of close primes.
5. **Staged attack** on remaining hard composites, cheapest first:
   a capped Pollard-Brent rho run (batch gcd 256) for medium factors,
   Pollard p-1 stage 1 with B=1000 via C-speed `pow`, rho resumed
   from saved state to a higher cap, p-1 extended to B=4000, then
   rho to completion. Rho state is preserved across stages, so no
   work is ever repeated; polynomial/start are derived from n and
   rotated on the rare cycle-modulo-n failure.

Verified byte-identical on all kit examples, against brute force for
small X, and against known factorizations for strong pseudoprimes,
Carmichael numbers, prime powers, squares, close-prime products and
sigma values above 2^64.
