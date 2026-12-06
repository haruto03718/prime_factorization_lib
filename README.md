# prime_factorization_lib

Factor integers up to roughly 10**18 using trial division, Pollard's rho with
Brent's cycle detection, and a deterministic Miller-Rabin primality test.

```python
from prime_factorization_lib import factorize, is_prime, pollard_rho, prime_factors

is_prime(10**18 + 9)          # True
pollard_rho(1000003 * 1000033)  # some non-trivial divisor, e.g. 1000003
prime_factors(360)            # [2, 2, 2, 3, 3, 5]
factorize(360)                # {2: 3, 3: 2, 5: 1}
```

## Why this exists

The standard library gives you `sympy`-free nothing for factoring, and pulling in
SymPy for a single `factorint` call is a heavy dependency. This package is the
small, dependency-free core: a deterministic Miller-Rabin that is a proof of
primality for every input below 3.3 * 10**24, and a Pollard's rho that uses
Brent's cycle detection so the common semiprime case is fast.

The trade-off is deliberate: Pollard's rho runs with a fixed iteration budget
rather than an unbounded loop. That makes every call total - no input can hang
the process - at the cost of occasionally returning `None` on an adversarial
input, in which case `factorize` falls back to trial division. The public
functions are pure and deterministic; there is no randomness anywhere.

## The awkward edge

`prime_factors` and `factorize` raise `ValueError` for `n < 2`. Zero, one, and
negative numbers have no prime factorization, and silently returning `[]` or
`{}` would hide a caller bug. If you want the empty result, check the bound
yourself. `is_prime` does not raise for those values: it returns `False`, which
is the mathematically correct answer.

`pollard_rho` returns `None` when `n` is prime, when `n < 2`, or when the rho
heuristic fails to separate a factor within its budget. It never returns `1`
or `n`; callers can treat any other return value as a genuine factor.
