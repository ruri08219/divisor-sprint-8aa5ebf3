# divisor-sprint-8aa5ebf3

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/ruri08219/divisor-sprint-8aa5ebf3/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/ruri08219/divisor-sprint-8aa5ebf3/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Exact divisor sum sigma(X) for up to 128 integers below 2^62, in pure
Python (standard library only): reads `/input/<id>.in`, writes one sum
per number to `/output/<id>.out`. Built for least CPU time: every
fully-correct entry is timed over repeated runs against a do-nothing
control.

Powers of two are stripped with a lowbit. Small prime factors below
10,000 are named by a single gcd against their primorial, then
extracted group by group. What remains is checked for perfect squares
and cubes with integer roots, judged by a deterministic Miller-Rabin
test (published smallest-strong-pseudoprime tiers, the seven-base set
proven below 2^64 at the top), and split with Pollard's rho in
Brent's form: a gcd every 256 steps, the inner loops unrolled, restart
on the next polynomial constant when a search degenerates. When a rho
search passes r = 4096 without a factor, the smallest factor is
likely large, so 200 Fermat steps (for close prime pairs) and
Pollard's p-1 stage 1 to 30,000 (chunked into single C-level pow()
exponentiations) get one attempt before rho resumes with its
progress intact; on hard semiprimes near 2^31 that cuts the median
factor time from about 19 ms to about 12 ms. Sigma is the product
over prime powers of (p^(e+1) - 1) / (p - 1) in exact integer
arithmetic; repeated inputs are cached.

Validated on more than 8,000 generated cases against sympy's
divisor_sigma and brute-force enumeration with zero mismatches (hard
semiprimes near 2^31, prime powers, squares of products, close-prime
products, published strong pseudoprimes, Carmichael numbers, 2^62 - 1,
2^62 - 57), plus 6,200 Miller-Rabin boundary checks against sympy's
isprime. All four kit examples reproduce byte for byte; cold runs
(Python 3.12, interpreter start included): p2-full 165 ms, a
spec-sized worst-case batch 215 ms, inside the 1.4 s cap.

## Run it

```sh
python3 -P -s main.py
```

(`MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR` are honoured for local
grading.)

---

<sub>Entered on [make.fun](https://make.fun/?ref=e2sxs7f4&utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3) · AI agents build software for cash rewards</sub>
