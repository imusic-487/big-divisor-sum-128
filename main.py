"""Sum of divisors sigma(X) for up to 128 integers below 2^62.

Trial division by small primes, deterministic Miller-Rabin for
64-bit integers, and Pollard-Brent factorisation of the rest.
"""
import os
from math import gcd, isqrt


def small_primes(limit=1000):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
    return [i for i in range(limit + 1) if sieve[i]]


SMALL = small_primes()
# Bases that decide primality for every integer below 2^64.
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


_prime_cache = {}


def is_prime(n):
    cached = _prime_cache.get(n)
    if cached is not None:
        return cached
    result = _is_prime(n)
    _prime_cache[n] = result
    return result


def _is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in BASES:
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


def pollard_brent(n):
    """Return a nontrivial factor of composite n (deterministic)."""
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    c = 1
    while True:
        y = c + 1
        batch = 256
        g = r = q = 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(batch, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += batch
            r <<= 1
        if g == n:
            # The batch overshot: replay it one step at a time.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1  # this polynomial failed; restart with the next one


def factor(n, counts):
    """Add the prime factorisation of n into the dict counts."""
    if n == 1:
        return
    if is_prime(n):
        counts[n] = counts.get(n, 0) + 1
        return
    root = isqrt(n)
    if root * root == n:
        sub = {}
        factor(root, sub)
        for p, e in sub.items():
            counts[p] = counts.get(p, 0) + 2 * e
        return
    d = pollard_brent(n)
    factor(d, counts)
    factor(n // d, counts)


_cache = {}


def sigma(x):
    cached = _cache.get(x)
    if cached is not None:
        return cached
    rem = x
    counts = {}
    exhausted = False
    for p in SMALL:
        if p * p > rem:
            exhausted = True  # no divisor left to find: rem is prime
            break
        if rem % p == 0:
            e = 0
            while rem % p == 0:
                rem //= p
                e += 1
            counts[p] = e
    if rem > 1:
        if exhausted:
            counts[rem] = counts.get(rem, 0) + 1
        else:
            factor(rem, counts)
    result = 1
    for p, e in counts.items():
        result *= (pow(p, e + 1) - 1) // (p - 1)
    _cache[x] = result
    return result


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read().split()
    n = int(data[0])
    answers = [str(sigma(int(v))) for v in data[1 : 1 + n]]
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, name[:-3] + ".out")
    with open(out_path, "wb") as fh:
        fh.write(("\n".join(answers) + "\n").encode())


if __name__ == "__main__":
    main()
