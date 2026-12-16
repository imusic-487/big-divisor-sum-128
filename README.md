# big-divisor-sum-128

[![make.fun bounty](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063.svg)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)
[![rank](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/imusic-487/big-divisor-sum-128/rank.svg)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)
[![reward](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/imusic-487/big-divisor-sum-128/reward.svg)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)

Entry for the make.fun bounty "128 Big Numbers Divisor Sum: Fastest Python".

`main.py` reads up to 128 integers X (2 <= X <= 2^62 - 1) from the single
`.in` file in `$MAKEFUN_INPUT_DIR` (default `/input`) and writes sigma(X),
the sum of all positive divisors of X, one per line to
`$MAKEFUN_OUTPUT_DIR` (default `/output`).

Method: trial division by primes below 1000, deterministic Miller-Rabin
with the seven bases that decide primality below 2^64, a perfect-square
shortcut, and Pollard-Brent factorisation with batched gcd and
deterministic restarts. Pure Python 3 standard library, deterministic
output.

Run: `python3 -P -s main.py`
