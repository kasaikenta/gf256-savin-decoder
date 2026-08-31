from __future__ import annotations

import random
import unittest

from gf256_savin import FunctionalSpace, GF256, InconsistentMessage, dual_basis, polynomial_basis


def polynomial_mul_reference(a: int, b: int, modulus: int = 0x11B) -> int:
    product = 0
    for bit in range(8):
        if (b >> bit) & 1:
            product ^= a << bit
    for degree in range(14, 7, -1):
        if (product >> degree) & 1:
            product ^= modulus << (degree - 8)
    return product


class FieldTests(unittest.TestCase):
    def setUp(self) -> None:
        self.field = GF256()

    def test_add_subtract_multiply_divide_and_inverse(self) -> None:
        for a in range(256):
            self.assertEqual(self.field.add(a, a), 0)
            self.assertEqual(self.field.sub(a, a), 0)
            self.assertEqual(self.field.mul(a, 0), 0)
            self.assertEqual(self.field.mul(a, 1), a)
            for b in (0, 1, 2, 0x53, 0xAE, 0xFF):
                self.assertEqual(self.field.mul(a, b), polynomial_mul_reference(a, b))
            if a:
                inverse = self.field.inv(a)
                self.assertEqual(self.field.mul(a, inverse), 1)
                self.assertEqual(self.field.div(a, a), 1)

    def test_trace_linearity_and_fast_bilinear_evaluation(self) -> None:
        for a in range(256):
            self.assertIn(self.field.trace(a), (0, 1))
            for b in range(256):
                self.assertEqual(self.field.trace(a ^ b), self.field.trace(a) ^ self.field.trace(b))
        rng = random.Random(801)
        for _ in range(2000):
            a = rng.randrange(256)
            x = rng.randrange(256)
            self.assertEqual(
                self.field.trace_product(a, x), self.field.trace(self.field.mul(a, x))
            )

    def test_trace_dual_basis(self) -> None:
        beta = polynomial_basis()
        dual = dual_basis(self.field, beta)
        for s in range(8):
            for t in range(8):
                self.assertEqual(
                    self.field.trace(self.field.mul(dual[s], beta[t])), int(s == t)
                )


class FunctionalSpaceTests(unittest.TestCase):
    def setUp(self) -> None:
        self.field = GF256()
        self.rng = random.Random(4404)

    def test_membership_value_and_conflict_detection(self) -> None:
        symbol = 0xA7
        space = FunctionalSpace()
        generators = [0x91, 0x2C, 0xE3, 0x44]
        for coefficient in generators:
            space.insert(coefficient, self.field.trace_product(coefficient, symbol))
        generated = {0}
        for coefficient in generators:
            generated |= {value ^ coefficient for value in tuple(generated)}
        for coefficient in range(256):
            self.assertEqual(space.contains(coefficient), coefficient in generated)
            if coefficient in generated:
                self.assertEqual(
                    space.evaluate(coefficient), self.field.trace_product(coefficient, symbol)
                )
        coefficient = next(a for a in range(1, 256) if space.contains(a))
        with self.assertRaises(InconsistentMessage):
            space.insert(coefficient, space.evaluate(coefficient) ^ 1)

    def test_random_subspaces_match_explicit_256_bit_masks(self) -> None:
        for _ in range(100):
            symbol = self.rng.randrange(256)
            space = FunctionalSpace()
            equations: list[tuple[int, int]] = []
            for _ in range(self.rng.randrange(9)):
                coefficient = self.rng.randrange(1, 256)
                bit = self.field.trace_product(coefficient, symbol)
                space.insert(coefficient, bit)
                equations.append((coefficient, bit))
            expected = 0
            for x in range(256):
                if all(self.field.trace_product(a, x) == b for a, b in equations):
                    expected |= 1 << x
            self.assertEqual(space.candidate_mask(self.field), expected)
            self.assertEqual(expected.bit_count(), 1 << (8 - space.rank))

    def test_intersection_domain_and_xor_value_map(self) -> None:
        symbol_left = 0x67
        symbol_right = 0xD2
        for _ in range(100):
            left = FunctionalSpace()
            right = FunctionalSpace()
            for _ in range(self.rng.randrange(9)):
                a = self.rng.randrange(1, 256)
                left.insert(a, self.field.trace_product(a, symbol_left))
            for _ in range(self.rng.randrange(9)):
                a = self.rng.randrange(1, 256)
                right.insert(a, self.field.trace_product(a, symbol_right))
            intersection = left.xor_intersection(right)
            for a in range(256):
                self.assertEqual(intersection.contains(a), left.contains(a) and right.contains(a))
                if intersection.contains(a):
                    self.assertEqual(
                        intersection.evaluate(a), left.evaluate(a) ^ right.evaluate(a)
                    )


if __name__ == "__main__":
    unittest.main()
