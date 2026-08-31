from __future__ import annotations

import random
import unittest

from gf256_savin import FunctionalSpace, GF256, TannerGraph
from gf256_savin.candidate import candidate_check_update
from gf256_savin.compressed import compressed_check_update, compressed_check_updates
from gf256_savin.spa import _uniform, spa_check_update


class LocalUpdateTests(unittest.TestCase):
    def setUp(self) -> None:
        self.field = GF256()
        self.rng = random.Random(9101922)

    def random_message_containing(self, symbol: int) -> FunctionalSpace:
        result = FunctionalSpace()
        for _ in range(self.rng.randrange(9)):
            coefficient = self.rng.randrange(1, 256)
            result.insert(coefficient, self.field.trace_product(coefficient, symbol))
        return result

    def test_variable_span_equals_candidate_intersection(self) -> None:
        for _ in range(200):
            symbol = self.rng.randrange(256)
            spaces = [self.random_message_containing(symbol) for _ in range(self.rng.randrange(1, 7))]
            combined = FunctionalSpace.span(spaces)
            explicit = (1 << 256) - 1
            for space in spaces:
                explicit &= space.candidate_mask(self.field)
            self.assertEqual(combined.candidate_mask(self.field), explicit)

    def test_random_single_check_outputs_match_candidate_masks(self) -> None:
        for _ in range(100):
            degree = self.rng.randrange(2, 7)
            coefficients = [self.rng.randrange(1, 256) for _ in range(degree)]
            symbols = [self.rng.randrange(256) for _ in range(degree - 1)]
            partial = 0
            for coefficient, symbol in zip(coefficients[:-1], symbols):
                partial ^= self.field.mul(coefficient, symbol)
            symbols.append(self.field.mul(self.field.inv(coefficients[-1]), partial))
            graph = TannerGraph([coefficients])
            spaces = [self.random_message_containing(symbol) for symbol in symbols]
            masks = [space.candidate_mask(self.field) for space in spaces]
            for edge in graph.edges:
                basis_output = compressed_check_update(
                    graph, 0, edge.index, spaces, self.field
                ).candidate_mask(self.field)
                mask_output = candidate_check_update(graph, 0, edge.index, masks, self.field)
                self.assertEqual(basis_output, mask_output)

    def test_prefix_suffix_check_outputs_match_direct_recomputation(self) -> None:
        for degree in range(1, 9):
            for _ in range(25):
                coefficients = [self.rng.randrange(1, 256) for _ in range(degree)]
                graph = TannerGraph([coefficients])
                spaces = [
                    self.random_message_containing(self.rng.randrange(256))
                    for _ in range(degree)
                ]
                batch = compressed_check_updates(graph, 0, spaces, self.field)
                self.assertEqual(set(batch), {edge.index for edge in graph.edges})
                for edge in graph.edges:
                    direct = compressed_check_update(graph, 0, edge.index, spaces, self.field)
                    self.assertEqual(batch[edge.index], direct)

    def test_bec_spa_check_messages_are_uniform_on_affine_support(self) -> None:
        for _ in range(50):
            degree = self.rng.randrange(2, 7)
            coefficients = [self.rng.randrange(1, 256) for _ in range(degree)]
            symbols = [self.rng.randrange(256) for _ in range(degree - 1)]
            partial = 0
            for coefficient, symbol in zip(coefficients[:-1], symbols):
                partial ^= self.field.mul(coefficient, symbol)
            symbols.append(self.field.mul(self.field.inv(coefficients[-1]), partial))
            graph = TannerGraph([coefficients])
            spaces = [self.random_message_containing(symbol) for symbol in symbols]
            distributions = [_uniform(space.candidate_mask(self.field)) for space in spaces]
            for edge in graph.edges:
                outgoing = spa_check_update(graph, 0, edge.index, distributions, self.field)
                positive = {probability for probability in outgoing if probability > 0.0}
                self.assertEqual(len(positive), 1)
                self.assertEqual(sum(outgoing), 1.0)


if __name__ == "__main__":
    unittest.main()
