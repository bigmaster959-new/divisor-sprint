"""Divisor Sum Sprint: exact sigma(X) for X < 2^62, built for speed.

Route per number: strip prime factors up to 5000 with batched gcds against
block primorials, recognise squares, decide primality with deterministic
Miller-Rabin bases for the size at hand, then split what is left with
Brent's Pollard rho.  A short rho budget runs first so small factors are
found cheaply; only a stubborn large cofactor earns a Pollard p-1 stage
(one C-level pow) before rho resumes from where it paused.
"""

import os
from math import gcd, isqrt


def _primes_upto(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            step = sieve[i * i :: i]
            sieve[i * i :: i] = b"\x00" * len(step)
    return [i for i in range(limit + 1) if sieve[i]]


_SMALL = _primes_upto(5000)

# Blocks of 64 small primes and each block's product.  One gcd against the
# whole primorial clears most numbers; blocks localise a small factor
# without scanning every prime.
_BLOCKS = []
for _i in range(0, len(_SMALL), 64):
    _chunk = _SMALL[_i : _i + 64]
    _prod = 1
    for _p in _chunk:
        _prod *= _p
    _BLOCKS.append((_prod, _chunk))
_PRIMORIAL = 1
for _prod, _ in _BLOCKS:
    _PRIMORIAL *= _prod


def _strip_small(n, counts):
    """Remove prime factors <= 5000 from n, recording them in counts."""
    if gcd(n, _PRIMORIAL) == 1:
        return n
    for prod, chunk in _BLOCKS:
        if n == 1:
            break
        if gcd(n, prod) == 1:
            continue
        for p in chunk:
            if p * p > n:
                counts[n] = counts.get(n, 0) + 1
                return 1
            if n % p == 0:
                e = 0
                while n % p == 0:
                    n //= p
                    e += 1
                counts[p] = counts.get(p, 0) + e
                if n == 1:
                    return 1
                if gcd(n, prod) == 1:
                    break
    return n


def _is_prime(n):
    """Deterministic Miller-Rabin for n < 2^64 (n odd, no factor <= 5000)."""
    if n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 341550071728321:
        bases = (2, 3, 5, 7, 11, 13, 17)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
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


def _brent_rounds(n, y, c, r, q, r_limit):
    """Brent rho rounds while r <= r_limit.

    Returns (factor, state); factor is None when the budget ran out, and
    state then resumes exactly where this call paused.  A factor of n
    means this polynomial collapsed and the caller should retry afresh.
    """
    g = 1
    x = y
    ys = y
    _gcd = gcd
    while g == 1:
        if r > r_limit:
            return None, (y, c, r, q)
        x = y
        for _ in range(r):
            y = (y * y + c) % n
        k = 0
        while k < r and g == 1:
            ys = y
            lim = 128 if r - k >= 128 else r - k
            for _ in range(lim):
                y = (y * y + c) % n
                q = q * (x - y) % n
            g = _gcd(q, n)
            k += 128
        r <<= 1
    if g == n:
        # The batch caught both factors at once; replay it step by step.
        while True:
            ys = (ys * ys + c) % n
            g = gcd(x - ys, n)
            if g > 1:
                break
    return g, None


def _rho_factor(n):
    """A nontrivial factor of composite n, via budgeted rho + p-1 + rho."""
    attempt = 0
    while True:
        c = 1 + (n + attempt * 131) % 97
        y = 2 + (n // 7 + attempt * 17) % 89
        factor, state = _brent_rounds(n, y, c, 1, 1, 512)
        if factor is None and n.bit_length() >= 48:
            factor = _p_minus_1(n)
        if factor is None:
            factor, _ = _brent_rounds(n, state[0], state[1], state[2],
                                      state[3], 1 << 62)
        if factor is not None and 1 < factor < n:
            return factor
        attempt += 1


_P1_EXPONENTS = {}


def _p1_exponent(bound):
    """Product of the prime powers <= bound (Pollard p-1 stage-1 exponent)."""
    if bound not in _P1_EXPONENTS:
        e = 1
        for p in _SMALL:
            if p > bound:
                break
            pe = p
            while pe * p <= bound:
                pe *= p
            e *= pe
        _P1_EXPONENTS[bound] = e
    return _P1_EXPONENTS[bound]


def _p_minus_1(n):
    """Try to split n by p-1 smoothness; None when it does not split."""
    a = pow(2, _p1_exponent(1000), n)
    g = gcd(a - 1, n)
    if 1 < g < n:
        return g
    if g == n:
        return None
    ratio = _p1_exponent(5000) // _p1_exponent(1000)
    a = pow(a, ratio, n)
    g = gcd(a - 1, n)
    if 1 < g < n:
        return g
    return None


def _factor_counts(n):
    counts = {}
    n = _strip_small(n, counts)
    if n == 1:
        return counts
    if n < 25000000:
        # No factor <= 5000 and below 5000^2: the cofactor itself is prime.
        counts[n] = counts.get(n, 0) + 1
        return counts
    root = isqrt(n)
    if root * root == n:
        for p, e in _factor_counts(root).items():
            counts[p] = counts.get(p, 0) + 2 * e
        return counts
    if _is_prime(n):
        counts[n] = counts.get(n, 0) + 1
        return counts
    if n > 1000000000:
        guess = round(n ** (1.0 / 3.0))
        for r in (guess - 1, guess, guess + 1):
            if r > 1 and r * r * r == n:
                for p, e in _factor_counts(r).items():
                    counts[p] = counts.get(p, 0) + 3 * e
                return counts
    d = _rho_factor(n)
    for part in (d, n // d):
        for p, e in _factor_counts(part).items():
            counts[p] = counts.get(p, 0) + e
    return counts


def sigma(n):
    total = 1
    for p, e in _factor_counts(n).items():
        if e == 1:
            total *= p + 1
        else:
            total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = []
    if os.path.isdir(in_dir):
        names = [name for name in os.listdir(in_dir) if name.endswith(".in")]
    if names:
        names.sort()
        with open(os.path.join(in_dir, names[0]), "rb") as fh:
            data = fh.read()
    else:
        import sys
        data = sys.stdin.buffer.read()
    values = list(map(int, data.split()))
    answers = []
    cache = {}
    for x in values[1 : 1 + values[0]]:
        hit = cache.get(x)
        if hit is None:
            hit = str(sigma(x))
            cache[x] = hit
        answers.append(hit)
    text = "\n".join(answers) + "\n"
    if names:
        os.makedirs(out_dir, exist_ok=True)
        out_name = names[0][:-3] + ".out"
        with open(os.path.join(out_dir, out_name), "w") as fh:
            fh.write(text)
    else:
        import sys
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
