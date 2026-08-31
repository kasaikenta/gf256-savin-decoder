from __future__ import annotations

import random
import unittest

from gf256_savin import (
    GF256,
    TannerGraph,
    decode_candidate_masks,
    decode_compressed,
    decode_exact_spa,
    decode_expanded,
)
from gf256_savin.common import residual_bit_erasures


SMALL_H = [
    [1, 2, 0, 3],
    [4, 0, 5, 1],
    [0, 7, 6, 2],
]


def nonzero_codeword(field: GF256) -> list[int]:
    chosen = 0xA7
    augmented = [
        list(row[:3]) + [field.mul(row[3], chosen)]
        for row in SMALL_H
    ]
    for col in range(3):
        pivot = next(r for r in range(col, 3) if augmented[r][col])
        augmented[col], augmented[pivot] = augmented[pivot], augmented[col]
        inverse = field.inv(augmented[col][col])
        augmented[col] = [field.mul(inverse, value) for value in augmented[col]]
        for row in range(3):
            if row == col or not augmented[row][col]:
                continue
            factor = augmented[row][col]
            augmented[row] = [
                left ^ field.mul(factor, right)
                for left, right in zip(augmented[row], augmented[col])
            ]
    return [augmented[row][3] for row in range(3)] + [chosen]


class DecoderEquivalenceTests(unittest.TestCase):
    def test_every_iteration_matches_on_random_small_graph(self) -> None:
        graph = TannerGraph(SMALL_H)
        rng = random.Random(20260811)
        symbols = nonzero_codeword(GF256())
        self.assertEqual(graph.syndrome(symbols, GF256()), (0, 0, 0))
        for _ in range(12):
            received = [rng.randrange(256) for _ in symbols]
            outputs = []
            for decoder in (
                decode_candidate_masks,
                decode_compressed,
                decode_expanded,
                decode_exact_spa,
            ):
                outputs.append(decoder(graph, symbols, received, GF256(), max_iterations=20))
            reference = outputs[0]
            for output in outputs[1:]:
                self.assertEqual(output.snapshots, reference.snapshots)
                self.assertEqual(output.posteriors, reference.posteriors)
                self.assertEqual(output.success, reference.success)
                self.assertEqual(
                    residual_bit_erasures(output.posteriors),
                    residual_bit_erasures(reference.posteriors),
                )

    def test_fixed_points_match_when_iteration_counts_are_ignored(self) -> None:
        graph = TannerGraph(SMALL_H)
        symbols = [0, 0, 0, 0]
        received = [0x55, 0xF0, 0x0F, 0x33]
        outputs = [
            decoder(graph, symbols, received, GF256(), max_iterations=30)
            for decoder in (decode_candidate_masks, decode_compressed, decode_expanded, decode_exact_spa)
        ]
        self.assertTrue(all(output.converged for output in outputs))
        self.assertTrue(all(output.posteriors == outputs[0].posteriors for output in outputs))


if __name__ == "__main__":
    unittest.main()
