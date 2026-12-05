"""Trial division, Pollard's rho, and Miller-Rabin primality testing.

Design notes
------------
The target range is n < 10**18.  For that range a deterministic Miller-Rabin
with the first twelve prime bases is a proof of primality, not a probabilistic
guess (Sorenson & Webster, 2015).  We rely on that fact so ``is_prime`` has no
randomness and never needs a fallback.

Pollard's rho is implemented with Brent's cycle detection and a fixed
iteration cap.  A fixed cap means a pathological input returns ``None`` rather
than looping forever; callers then fall back to trial division.  This keeps the
library total (no input hangs) at the cost of occasionally doing more work.
"""

from __future__ import annotations

import math
from typing import Dict, List, Optional

# First twelve primes.  Deterministic Miller-Rabin for n < 3,317,044,064,679,887,385,961,981.
# That bound is far above 10**18, so the test is a proof in our target range.
_MILLER_RABIN_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)

# Small primes used for trial division before invoking rho.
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


def _is_perfect_square(n: int) -> bool:
    """Return True when n is a perfect square.

    Integer ``math.isqrt`` avoids the float rounding that ``math.sqrt`` can hit
    above 2**53.
    """
    if n < 0:
        return False
    root = math.isqrt(n)
    return root * root == n


def is_prime(n: int) -> bool:
    """Return True if ``n`` is a prime number.

    Deterministic for every ``n < 3.3 * 10**24``.  The function is total: it
    returns a bool for any integer, including negatives and zero.
    """
    if not isinstance(n, int):
        raise TypeError("is_prime expects an int")
    if n < 2:
        return False
    for p in _SMALL_PRIMES:
        if n == p:
            return True
        if n % p == 0:
            return False

    # Write n - 1 as d * 2**s with d odd.
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1

    for a in _MILLER_RABIN_BASES:
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _pollard_rho_brent(n: int, seed: int) -> Optional[int]:
    """Brent's variant of Pollard's rho with a fixed iteration budget.

    ``seed`` selects the polynomial constant.  A fixed budget keeps the
    function total; on failure we return ``None`` so the caller can retry with
    a different seed or fall back to trial division.
    """
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3

    y = seed % n
    c = (seed * seed + 1) % n
    m = 128
    g = 1
    r = 1
    q = 1
    x = y
    ys = y

    # Budget scales with the expected rho cost O(n**1/4).  We cap generously
    # to keep worst-case latency bounded on adversarial semiprimes.
    budget = 1 << 20
    while g == 1 and budget > 0:
        x = y
        for _ in range(r):
            y = (y * y + c) % n
        k = 0
        while k < r and g == 1:
            ys = y
            limit = min(m, r - k)
            for _ in range(limit):
                y = (y * y + c) % n
                q = (q * abs(x - y)) % n
            g = math.gcd(q, n)
            k += m
            budget -= limit
            if budget <= 0:
                break
        r <<= 1

    if g == n:
        # Backtrack one step at a time to recover the factor.
        g = 1
        while g == 1:
            ys = (ys * ys + c) % n
            g = math.gcd(abs(x - ys), n)
    if g == n:
        return None
    return g


def pollard_rho(n: int) -> Optional[int]:
    """Return a non-trivial divisor of composite ``n``, or ``None`` on failure.

    Returns ``None`` when ``n`` is prime or when the rho heuristic fails to
    separate a factor within its iteration budget.  Callers are expected to
    handle ``None`` (for example by falling back to trial division).
    """
    if not isinstance(n, int):
        raise TypeError("pollard_rho expects an int")
    if n < 2:
        return None
    if is_prime(n):
        return None
    # Try a handful of deterministic seeds; the brief specifies no randomness,
    # so we cycle through fixed constants rather than calling random().
    for seed in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53):
        factor = _pollard_rho_brent(n, seed)
        if factor is not None and 1 < factor < n:
            return factor
    return None


def _trial_divide(n: int, factors: List[int]) -> int:
    """Strip small prime factors of ``n`` into ``factors`` and return the rest."""
    for p in _SMALL_PRIMES:
        if p * p > n:
            break
        while n % p == 0:
            factors.append(p)
            n //= p
    return n


def _factor_recursive(n: int, factors: List[int]) -> None:
    """Recursively split ``n`` into prime factors appended to ``factors``."""
    if n == 1:
        return
    if is_prime(n):
        factors.append(n)
        return
    divisor = pollard_rho(n)
    if divisor is None:
        # Fall back to trial division up to sqrt(n).  Slow, but total.
        d = 2
        while d * d <= n:
            if n % d == 0:
                _factor_recursive(d, factors)
                _factor_recursive(n // d, factors)
                return
            d += 1 if d == 2 else 2
        factors.append(n)
        return
    _factor_recursive(divisor, factors)
    _factor_recursive(n // divisor, factors)


def prime_factors(n: int) -> List[int]:
    """Return the prime factors of ``n`` in non-decreasing order.

    Raises ``ValueError`` for ``n < 2``.  The list contains each prime once
    per exponent, so ``prime_factors(12) == [2, 2, 3]``.
    """
    if not isinstance(n, int):
        raise TypeError("prime_factors expects an int")
    if n < 2:
        raise ValueError("prime_factors requires n >= 2")
    factors: List[int] = []
    remaining = _trial_divide(n, factors)
    if remaining > 1:
        _factor_recursive(remaining, factors)
    factors.sort()
    return factors


def factorize(n: int) -> Dict[int, int]:
    """Return the prime factorization of ``n`` as a ``{prime: exponent}`` dict.

    Raises ``ValueError`` for ``n < 2``.  Keys are sorted ascending in the
    returned mapping for deterministic iteration.
    """
    if not isinstance(n, int):
        raise TypeError("factorize expects an int")
    if n < 2:
        raise ValueError("factorize requires n >= 2")
    result: Dict[int, int] = {}
    for p in prime_factors(n):
        result[p] = result.get(p, 0) + 1
    return dict(sorted(result.items()))
