# Divisor Sum Sprint: Fastest Python

[![make.fun bounty](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/tranquilnaturevista-code/divisor-sum-sprint/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/tranquilnaturevista-code/divisor-sum-sprint/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Entry for the make.fun bounty [Divisor Sum Sprint: Fastest Python](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3) ($2.01 pool, free to enter).

`main.py` reads the one file in `/input`, and for each of the up to 128
integers below 2^62 writes the exact sum of its positive divisors to the
matching file in `/output`. Small factors are stripped with a single gcd
against the primorial of the primes below 1000, primality is decided by
the Miller-Rabin bases proven for n < 2^64 (fewer for smaller n), exact
square and cube checks keep prime powers away from the factoriser, and
the rest is split by Pollard's rho with Brent's cycle search, batched
gcds and deterministic restarts. Repeated inputs are answered from a
cache, and all arithmetic is exact (sigma can pass 2^64).

## Run

```sh
python3 -P -s main.py
```

## License

MIT - see [LICENSE](LICENSE).
