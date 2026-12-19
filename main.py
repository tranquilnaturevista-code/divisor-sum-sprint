"""Divisor Sum Sprint: exact sigma(x) for up to 128 integers below 2^62.

Reads the single file in /input and writes the matching file in /output
(falling back to stdin/stdout when /input does not exist, for local runs).

Method, fastest first:
  * one C-level gcd against the primorial of the primes below 1000 strips
    every small factor at once (a gcd of 1 means there are none, which is
    the common case for large primes and hard semiprimes);
  * a deterministic Miller-Rabin test for n < 2^64 (the seven known bases,
    fewer for smaller n, where fewer bases are already proven);
  * an exact square check (math.isqrt), so squares of large primes never
    reach Pollard rho, plus an exact cube check;
  * Pollard's rho with Brent's cycle search, batched gcds and
    deterministic restarts (x^2 + c for c = 1, 2, 3, ...), so a cycle
    that closes without a factor just moves to the next constant.
Repeated inputs are answered from a cache.  Everything is exact integer
arithmetic; sigma can exceed 2^64 and is kept in Python ints throughout.
"""

import os
import sys
from math import gcd, isqrt

# Primes below 1000, and their product.  gcd(n, PRIMORIAL) reveals every
# prime factor of n below 1000 in a single C call.
_SMALL_PRIMES = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67,
    71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149,
    151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223, 227, 229,
    233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283, 293, 307, 311, 313,
    317, 331, 337, 347, 349, 353, 359, 367, 373, 379, 383, 389, 397, 401, 409,
    419, 421, 431, 433, 439, 443, 449, 457, 461, 463, 467, 479, 487, 491, 499,
    503, 509, 521, 523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601,
    607, 613, 617, 619, 631, 641, 643, 647, 653, 659, 661, 673, 677, 683, 691,
    701, 709, 719, 727, 733, 739, 743, 751, 757, 761, 769, 773, 787, 797, 809,
    811, 821, 823, 827, 829, 839, 853, 857, 859, 863, 877, 881, 883, 887, 907,
    911, 919, 929, 937, 941, 947, 953, 967, 971, 977, 983, 991, 997,
)
_PRIMORIAL = 1
for _p in _SMALL_PRIMES:
    _PRIMORIAL *= _p

# Miller-Rabin bases proven deterministic for every n < 2^64.
_BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_prime(n):
    """Deterministic primality for n < 2^64 (n odd, no factor below 1000)."""
    # Fewer bases are already proven below these bounds (Sorenson-Webster).
    if n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
    else:
        bases = _BASES_64
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _pollard_brent(n):
    """Return a nontrivial factor of composite n (no factor below 1000)."""
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                m = r - k
                if m > 256:
                    m = 256
                # Batched product of differences, unrolled by eight and
                # reduced only once per eight steps: the sign is
                # irrelevant, gcd(q, n) only sees |q|.
                steps = m
                while steps >= 8:
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    q %= n
                    steps -= 8
                while steps:
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    steps -= 1
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            # The batch caught both factors at once; replay it step by
            # step to isolate one.  If even that closes on n itself, this
            # constant is unlucky for n: restart with the next one.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
            if g == n:
                c += 1
                continue
        return g


def _factor_into(n, out):
    """Append the prime factors of n (with multiplicity) to out.

    n has no prime factor below 1000 left, except when called on a root
    extracted below, whose small factors are stripped again first.
    """
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        g = gcd(m, _PRIMORIAL)
        if g != 1:
            # Small factors present (only via a root): split them off.
            for p in _SMALL_PRIMES:
                if p * p > m:
                    break
                while m % p == 0:
                    out.append(p)
                    m //= p
                if m == 1:
                    break
            if m == 1:
                continue
        if _is_prime(m):
            out.append(m)
            continue
        root = isqrt(m)
        if root * root == m:
            stack.append(root)
            stack.append(root)
            continue
        # Exact cube check: a float estimate, verified by cubing, so a
        # near-miss can never be taken for a cube.
        est = round(m ** (1.0 / 3.0))
        for cand in (est - 1, est, est + 1):
            if cand > 1 and cand * cand * cand == m:
                stack.append(cand)
                stack.append(cand)
                stack.append(cand)
                break
        else:
            d = _pollard_brent(m)
            stack.append(d)
            stack.append(m // d)


def sigma(x):
    """Sum of all positive divisors of x (2 <= x < 2^62), exactly."""
    factors = []
    m = x
    if gcd(m, _PRIMORIAL) != 1:
        for p in _SMALL_PRIMES:
            if p * p > m:
                break
            while m % p == 0:
                factors.append(p)
                m //= p
            if m == 1:
                break
    if m > 1:
        _factor_into(m, factors)
    factors.sort()
    result = 1
    i = 0
    total = len(factors)
    while i < total:
        p = factors[i]
        term = 1 + p
        power = p
        i += 1
        while i < total and factors[i] == p:
            power *= p
            term += power
            i += 1
        result *= term
    return result


def solve(data):
    numbers = data.split()
    if not numbers:
        return b""
    count = int(numbers[0])
    cache = {}
    lines = []
    append = lines.append
    for token in numbers[1:1 + count]:
        x = int(token)
        answer = cache.get(x)
        if answer is None:
            answer = sigma(x)
            cache[x] = answer
        append(str(answer))
    return ("\n".join(lines) + "\n").encode()


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as handle:
            data = handle.read()
        stem = name[:-3] if name.endswith(".in") else name
        with open("/output/" + stem + ".out", "wb") as handle:
            handle.write(solve(data))
    else:
        sys.stdout.buffer.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
