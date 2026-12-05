"""Integer factorization for values up to roughly 10**18.

Public API:

* :func:`factorize` - return the prime factorization as a dict.
* :func:`prime_factors` - return the prime factors as a sorted list with
  multiplicity.
* :func:`is_prime` - deterministic Miller-Rabin for n < 3.3 * 10**24.
* :func:`pollard_rho` - one non-trivial factor of a composite n.
"""

from .core import factorize, is_prime, pollard_rho, prime_factors

__all__ = ["factorize", "prime_factors", "is_prime", "pollard_rho"]

__version__ = "1.0.0"
