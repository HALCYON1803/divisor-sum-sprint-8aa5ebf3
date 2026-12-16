"""Divisor Sum Sprint: sigma(X) for X < 2^62, fastest Python.

Pipeline per distinct X: primorial-gcd small-factor extraction,
square/cube shortcut, deterministic Miller-Rabin (< 2^64), short
Fermat scan for close prime pairs, then a staged attack on hard
composites: short Pollard-Brent rho, Pollard p-1 (C-speed pow,
B=1000 then extended to B=4000), rho resumed with no work lost.
Sigma from the factor dict; duplicate inputs are cached.
"""
import os
from math import gcd, isqrt


def _primes(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i::i] = b"\x00" * len(sieve[i * i::i])
    return [i for i in range(limit + 1) if sieve[i]]


_ALL_PRIMES = _primes(4000)
SMALL_PRIMES = [p for p in _ALL_PRIMES if p < 1000]
PRIMORIAL = 1
for _p in SMALL_PRIMES:
    PRIMORIAL *= _p
# Pollard p-1 exponents: lcm(1..B) = product of prime powers <= B, staged
# B=1000 first, then extended to B=4000 by raising to the ratio.
PM1_EXP_1000 = 1
PM1_EXP_4000 = 1
for _p in _ALL_PRIMES:
    _pe = _p
    while _pe * _p <= 1000:
        _pe *= _p
    if _p <= 1000:
        PM1_EXP_1000 *= _pe
    while _pe * _p <= 4000:
        _pe *= _p
    PM1_EXP_4000 *= _pe
PM1_RATIO = PM1_EXP_4000 // PM1_EXP_1000
# Deterministic strong Miller-Rabin bases for n < 2^64.
MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
MR_BASES_SMALL = (2, 7, 61)  # deterministic for n < 2^32


def is_prime(n):
    """Deterministic Miller-Rabin for n < 2^64 (n odd, no factor < 1000)."""
    d = n - 1
    s = 0
    while d & 1 == 0:
        d >>= 1
        s += 1
    bases = MR_BASES_SMALL if n < 4294967296 else MR_BASES
    for a in bases:
        a %= n
        if a == 0:
            continue
        v = pow(a, d, n)
        if v == 1 or v == n - 1:
            continue
        for _ in range(s - 1):
            v = v * v % n
            if v == n - 1:
                break
        else:
            return False
    return True


def fermat(n, cap):
    """Short Fermat scan: catches products of two close primes."""
    a = isqrt(n) + 1
    b2 = a * a - n
    for _ in range(cap):
        b = isqrt(b2)
        if b * b == b2 and a - b > 1:
            return a - b
        b2 += 2 * a + 1
        a += 1
    return None


def pollard_brent(n, cap=0, state=None):
    """Brent's rho. Return (factor, None), or (None, state) if the
    evaluation cap is hit at a phase boundary; pass state back in to
    resume exactly where it stopped (used to interleave Pollard p-1)."""
    if state is None:
        attempt, c, y, r, q, evals = 0, 1 + n % 1000003, (n >> 16) % n + 2, 1, 1, 0
    else:
        attempt, c, y, r, q, evals = state
    while True:
        x = y
        for _ in range(r):
            y = (y * y + c) % n
        evals += r
        k = 0
        g = 1
        ys = y
        while k < r and g == 1:
            ys = y
            m = 256 if r - k > 256 else r - k
            for _ in range(m):
                y = (y * y + c) % n
                q = q * (x - y) % n
            evals += m
            g = gcd(q, n)
            k += m
        if g > 1:
            if g == n:
                # Backtrack through the last batch one step at a time.
                g = 1
                while g == 1:
                    ys = (ys * ys + c) % n
                    g = gcd(abs(x - ys), n)
            if g != n:
                return g, None
            # Cycle modulo n itself; retry with a new polynomial.
            attempt += 1
            c = 1 + (n + attempt * 1000003) % 1000003
            y = (n >> 16) % n + 2 + attempt
            r = 1
            q = 1
            continue
        r *= 2
        if cap and evals >= cap:
            return None, (attempt, c, y, r, q, evals)


def factorize(x):
    """Return dict {prime: exponent} for x >= 2."""
    fac = {}
    stack = [(x, 1)]
    while stack:
        n, mult = stack.pop()
        # Extract every prime factor < 1000 with one primorial gcd.
        g = gcd(n, PRIMORIAL)
        if g > 1:
            idx = 0
            while g > 1:
                # Find the smallest prime factor of g (all are < 1000).
                while True:
                    p = SMALL_PRIMES[idx]
                    if p * p > g:
                        p = g
                        break
                    if g % p == 0:
                        break
                    idx += 1
                e = 0
                while n % p == 0:
                    n //= p
                    e += 1
                fac[p] = fac.get(p, 0) + e * mult
                while g % p == 0:
                    g //= p
        if n == 1:
            continue
        r = isqrt(n)
        if r * r == n:
            stack.append((r, mult * 2))
            continue
        if n > 1000000000:
            r = round(n ** (1 / 3))
            for cand in (r - 2, r - 1, r, r + 1, r + 2):
                if cand > 1 and cand * cand * cand == n:
                    stack.append((cand, mult * 3))
                    break
            else:
                cand = None
            if cand is not None:
                continue
        if is_prime(n):
            fac[n] = fac.get(n, 0) + mult
            continue
        # Composite with all prime factors >= 1000.
        d = None
        if n > 1 << 40:
            d = fermat(n, 64)
        if d is None and n > 1 << 44:
            # Staged attack, cheapest first, rho resumed with no work lost:
            # short rho (medium factors), p-1 B=1000, longer rho, p-1
            # extended to B=4000, then rho to completion.
            d, state = pollard_brent(n, cap=2048)
            if d is None:
                a = pow(2, PM1_EXP_1000, n)
                g = gcd(a - 1, n)
                if g == n:  # both sides smooth for base 2; try base 3
                    g = gcd(pow(3, PM1_EXP_1000, n) - 1, n)
                if 1 < g < n:
                    d = g
                else:
                    d, state = pollard_brent(n, cap=8192, state=state)
                    if d is None:
                        g = gcd(pow(a, PM1_RATIO, n) - 1, n)
                        if 1 < g < n:
                            d = g
                        else:
                            d, _ = pollard_brent(n, state=state)
        if d is None:
            d, _ = pollard_brent(n)
        stack.append((d, mult))
        stack.append((n // d, mult))
    return fac


def sigma(x):
    total = 1
    for p, e in factorize(x).items():
        if e == 1:
            total *= p + 1
        else:
            term = 1
            pe = 1
            for _ in range(e):
                pe *= p
                term += pe
            total *= term
    return total


def main():
    in_dir = os.getenv("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.getenv("MAKEFUN_OUTPUT_DIR", "/output")
    name = [f for f in os.listdir(in_dir) if f.endswith(".in")][0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    cache = {}
    out = []
    for x in nums[1:1 + nums[0]]:
        s = cache.get(x)
        if s is None:
            s = sigma(x)
            cache[x] = s
        out.append(str(s))
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
