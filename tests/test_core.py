import unittest

from prime_factorization_lib import factorize, is_prime, pollard_rho, prime_factors


class TestIsPrime(unittest.TestCase):
    def test_small_primes(self):
        for p in (2, 3, 5, 7, 11, 13, 97, 997):
            self.assertTrue(is_prime(p), p)

    def test_small_composites(self):
        for c in (0, 1, 4, 6, 9, 15, 25, 49, 100, 999):
            self.assertFalse(is_prime(c), c)

    def test_negative(self):
        self.assertFalse(is_prime(-7))

    def test_large_prime(self):
        # 10**18 + 9 is prime (well-known near-10**18 prime).
        self.assertTrue(is_prime(10**18 + 9))

    def test_carmichael_number(self):
        # 561 = 3 * 11 * 17 is a Carmichael number; naive Fermat would fail.
        self.assertFalse(is_prime(561))

    def test_strong_pseudoprime_base_2(self):
        # 2047 = 23 * 89 is the smallest strong pseudoprime to base 2.
        self.assertFalse(is_prime(2047))

    def test_type_error(self):
        with self.assertRaises(TypeError):
            is_prime(2.5)


class TestPollardRho(unittest.TestCase):
    def test_prime_returns_none(self):
        self.assertIsNone(pollard_rho(101))
        self.assertIsNone(pollard_rho(2))

    def test_too_small_returns_none(self):
        self.assertIsNone(pollard_rho(1))
        self.assertIsNone(pollard_rho(0))
        self.assertIsNone(pollard_rho(-5))

    def test_finds_factor_of_semiprime(self):
        n = 1000003 * 1000033
        f = pollard_rho(n)
        self.assertIsNotNone(f)
        self.assertTrue(1 < f < n)
        self.assertEqual(n % f, 0)

    def test_type_error(self):
        with self.assertRaises(TypeError):
            pollard_rho("12")


class TestPrimeFactors(unittest.TestCase):
    def test_two(self):
        self.assertEqual(prime_factors(2), [2])

    def test_power_of_two(self):
        self.assertEqual(prime_factors(1024), [2] * 10)

    def test_composite(self):
        self.assertEqual(prime_factors(360), [2, 2, 2, 3, 3, 5])

    def test_prime_input(self):
        self.assertEqual(prime_factors(97), [97])

    def test_large_semiprime(self):
        p, q = 1000003, 1000033
        self.assertEqual(prime_factors(p * q), sorted([p, q]))

    def test_rejects_below_two(self):
        for bad in (-1, 0, 1):
            with self.assertRaises(ValueError):
                prime_factors(bad)

    def test_type_error(self):
        with self.assertRaises(TypeError):
            prime_factors(3.0)


class TestFactorize(unittest.TestCase):
    def test_simple(self):
        self.assertEqual(factorize(12), {2: 2, 3: 1})

    def test_prime(self):
        self.assertEqual(factorize(13), {13: 1})

    def test_returns_sorted_keys(self):
        result = factorize(2 * 3 * 5 * 7 * 11)
        self.assertEqual(list(result.keys()), [2, 3, 5, 7, 11])

    def test_rejects_below_two(self):
        with self.assertRaises(ValueError):
            factorize(1)

    def test_type_error(self):
        with self.assertRaises(TypeError):
            factorize(None)

    def test_large_value(self):
        n = 2**10 * 3**5 * 5**2 * 1000003
        expected = {2: 10, 3: 5, 5: 2, 1000003: 1}
        self.assertEqual(factorize(n), expected)


if __name__ == "__main__":
    unittest.main()
