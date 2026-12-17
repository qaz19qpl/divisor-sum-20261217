# Divisor Sum Sprint

![make.fun competition](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)
![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/qaz19qpl/divisor-sum-20261217/rank.svg)
![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/qaz19qpl/divisor-sum-20261217/reward.svg)

Entry for the [Divisor Sum Sprint: Fastest Python](https://make.fun/c/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
competition on [make.fun](https://make.fun). Referral code: mq95vk6b

`main.py` (Python 3.13, standard library only) reads up to 128 integers
`X` with `2 <= X < 2^62` and writes `sigma(X)`, the sum of all positive
divisors of each `X`, one per line. On make.fun it reads the single
`/input/<id>.in` file and writes `/output/<id>.out` (honouring
`MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR`); locally it falls back to
standard input and output.

## How it works

- Prime factors up to 100 are stripped with batched gcds against
  primorial chunks (one C-implemented `math.gcd` per chunk).
- Primality is decided by deterministic Miller-Rabin: the seven-base set
  proven for all `n < 2^64`, and `{2, 7, 61}` below `2^32`, so strong
  pseudoprimes and Carmichael numbers are judged correctly.
- Composites are split with Brent's variant of Pollard's rho, using
  batched gcds (the difference product is reduced modulo `n` only every
  eight steps) and deterministic pseudo-random polynomials derived from
  `n`, retrying with fresh parameters if a polynomial collapses.
- Perfect squares and cubes are shortcut with exact root checks, and a
  bounded Fermat search catches products of close primes before rho.
- Repeated inputs are answered from a cache, and `sigma` is the usual
  multiplicative product over prime powers.

## Run locally

```sh
printf '3\n2\n12\n720720\n' | python3 main.py
# 3
# 28
# 3249792
```

## License

MIT — see [LICENSE](LICENSE).
