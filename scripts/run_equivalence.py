#!/usr/bin/env python3
"""Reproducible exhaustive and Monte Carlo BEC equivalence checks."""

from __future__ import annotations

import argparse
import hashlib
import json
import platform
import random
import time
from pathlib import Path

from gf256_savin import (
    FunctionalSpace,
    GF256,
    TannerGraph,
    channel_mask,
    channel_space,
    decode_candidate_masks,
    decode_compressed,
    dual_basis,
)
from gf256_savin.candidate import candidate_check_update
from gf256_savin.common import residual_bit_erasures
from gf256_savin.compressed import compressed_check_update
from gf256_savin.expanded import (
    expanded_candidate_mask,
    expanded_channel,
    expanded_check_update,
)
from gf256_savin.spa import _support, _uniform, spa_check_update


def exhaustive_two_symbol_check() -> dict[str, int | float | bool]:
    """Enumerate all 2^16 erasure patterns of one degree-two check.

    Each variable has degree one, so its extrinsic message is always its channel
    message.  One check update followed by the posterior intersection is
    therefore already the exact flooding fixed point.
    """
    started = time.perf_counter()
    field = GF256()
    graph = TannerGraph([[1, 0x53]])
    dual = dual_basis(field)
    channels_basis = [channel_space(0, received, dual) for received in range(256)]
    channels_mask = [channel_mask(0, received) for received in range(256)]
    output_to_zero_basis = []
    output_to_one_basis = []
    output_to_zero_mask = []
    output_to_one_mask = []
    output_to_zero_expanded_mask = []
    output_to_one_expanded_mask = []
    output_to_zero_spa_mask = []
    output_to_one_spa_mask = []
    for received in range(256):
        spaces = [channels_basis[received], channels_basis[received]]
        masks = [channels_mask[received], channels_mask[received]]
        b0 = compressed_check_update(graph, 0, 0, spaces, field)
        b1 = compressed_check_update(graph, 0, 1, spaces, field)
        m0 = candidate_check_update(graph, 0, 0, masks, field)
        m1 = candidate_check_update(graph, 0, 1, masks, field)
        if b0.candidate_mask(field) != m0 or b1.candidate_mask(field) != m1:
            raise AssertionError("precomputed local outputs differ")
        expanded = expanded_channel(0, received, dual)
        expanded_messages = [expanded, expanded]
        e0 = expanded_candidate_mask(
            expanded_check_update(graph, 0, 0, expanded_messages, field), field
        )
        e1 = expanded_candidate_mask(
            expanded_check_update(graph, 0, 1, expanded_messages, field), field
        )
        distribution = _uniform(channels_mask[received])
        spa_messages = [distribution, distribution]
        s0 = _support(spa_check_update(graph, 0, 0, spa_messages, field))
        s1 = _support(spa_check_update(graph, 0, 1, spa_messages, field))
        if not (m0 == e0 == s0 and m1 == e1 == s1):
            raise AssertionError("candidate, expanded, compressed, and SPA local supports differ")
        output_to_zero_basis.append(b0)
        output_to_one_basis.append(b1)
        output_to_zero_mask.append(m0)
        output_to_one_mask.append(m1)
        output_to_zero_expanded_mask.append(e0)
        output_to_one_expanded_mask.append(e1)
        output_to_zero_spa_mask.append(s0)
        output_to_one_spa_mask.append(s1)
    successes = 0
    for received_zero in range(256):
        for received_one in range(256):
            mask_post_zero = channels_mask[received_zero] & output_to_zero_mask[received_one]
            mask_post_one = channels_mask[received_one] & output_to_one_mask[received_zero]
            expanded_post_zero = channels_mask[received_zero] & output_to_zero_expanded_mask[received_one]
            expanded_post_one = channels_mask[received_one] & output_to_one_expanded_mask[received_zero]
            spa_post_zero = channels_mask[received_zero] & output_to_zero_spa_mask[received_one]
            spa_post_one = channels_mask[received_one] & output_to_one_spa_mask[received_zero]
            if not (
                mask_post_zero == expanded_post_zero == spa_post_zero
                and mask_post_one == expanded_post_one == spa_post_one
            ):
                raise AssertionError(
                    f"four-way posterior mismatch for {received_zero:#04x}, {received_one:#04x}"
                )
            mask_success = mask_post_zero.bit_count() == 1 and mask_post_one.bit_count() == 1
            basis_post_zero = FunctionalSpace.span(
                [channels_basis[received_zero], output_to_zero_basis[received_one]]
            )
            basis_post_one = FunctionalSpace.span(
                [channels_basis[received_one], output_to_one_basis[received_zero]]
            )
            basis_mask_zero = basis_post_zero.candidate_mask(field)
            basis_mask_one = basis_post_one.candidate_mask(field)
            if basis_mask_zero != mask_post_zero or basis_mask_one != mask_post_one:
                raise AssertionError(
                    f"compressed posterior mismatch for {received_zero:#04x}, {received_one:#04x}"
                )
            basis_success = basis_mask_zero.bit_count() == 1 and basis_mask_one.bit_count() == 1
            if basis_success != mask_success:
                raise AssertionError(
                    f"success mismatch for received masks {received_zero:#04x}, {received_one:#04x}"
                )
            successes += mask_success
    return {
        "patterns": 1 << 16,
        "successes": successes,
        "failures": (1 << 16) - successes,
        "samplewise_match": True,
        "decoders_compared": 4,
        "seconds": time.perf_counter() - started,
    }


def regular_3_6_graph(seed: int = 1234) -> TannerGraph:
    rng = random.Random(seed)
    n = 12
    m = 6
    matrix = [[0] * n for _ in range(m)]
    for variable in range(n):
        for check in (variable % m, (variable + 1) % m, (variable + 3) % m):
            if matrix[check][variable]:
                raise AssertionError("construction produced a parallel edge")
            matrix[check][variable] = rng.randrange(1, 256)
    assert all(sum(value != 0 for value in row) == 6 for row in matrix)
    return TannerGraph(matrix)


def monte_carlo(samples: int, erasure_probability: float, seed: int) -> dict[str, int | float | bool]:
    started = time.perf_counter()
    rng = random.Random(seed)
    graph = regular_3_6_graph(seed ^ 0xBEEF)
    graph_json = json.dumps(graph.matrix, separators=(",", ":"))
    word = [0] * graph.n_variables
    frame_errors = 0
    residual_bits = 0
    total_candidate_iterations = 0
    total_compressed_iterations = 0
    for sample in range(samples):
        received = []
        for _ in range(graph.n_variables):
            mask = 0
            for bit in range(8):
                if rng.random() >= erasure_probability:
                    mask |= 1 << bit
            received.append(mask)
        candidate = decode_candidate_masks(
            graph, word, received, GF256(), max_iterations=50, record_history=False
        )
        compressed = decode_compressed(
            graph, word, received, GF256(), max_iterations=50, record_history=False
        )
        if candidate.posteriors != compressed.posteriors:
            raise AssertionError(f"posterior mismatch at Monte Carlo sample {sample}")
        candidate_residual = residual_bit_erasures(candidate.posteriors)
        compressed_residual = residual_bit_erasures(compressed.posteriors)
        if candidate_residual != compressed_residual or candidate.success != compressed.success:
            raise AssertionError(f"BER/FER decision mismatch at sample {sample}")
        if (
            candidate.iterations != compressed.iterations
            or candidate.converged != compressed.converged
            or not candidate.converged
        ):
            raise AssertionError(f"convergence mismatch at sample {sample}")
        frame_errors += not candidate.success
        residual_bits += candidate_residual
        total_candidate_iterations += candidate.iterations
        total_compressed_iterations += compressed.iterations
    return {
        "samples": samples,
        "n": graph.n_variables,
        "edges": graph.n_edges,
        "bit_erasure_probability": erasure_probability,
        "seed": seed,
        "graph_seed": seed ^ 0xBEEF,
        "graph_sha256": hashlib.sha256(graph_json.encode()).hexdigest(),
        "max_iterations": 50,
        "all_zero_codeword": True,
        "all_converged": True,
        "samplewise_match": True,
        "frame_errors": frame_errors,
        "fer": frame_errors / samples,
        "residual_bit_erasures": residual_bits,
        "ber_erasure_rate": residual_bits / (samples * graph.n_variables * 8),
        "expected_ber_under_random_ties": residual_bits / (2 * samples * graph.n_variables * 8),
        "candidate_mean_iterations": total_candidate_iterations / samples,
        "compressed_mean_iterations": total_compressed_iterations / samples,
        "seconds": time.perf_counter() - started,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--samples", type=int, default=100)
    parser.add_argument("--erasure-probability", type=float, default=0.45)
    parser.add_argument("--seed", type=int, default=20260811)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    report = {
        "schema": "gf256-savin-bec-equivalence-v2",
        "field_modulus": "0x11b",
        "environment": {
            "python": platform.python_version(),
            "platform": platform.platform(),
            "machine": platform.machine(),
        },
        "exhaustive": exhaustive_two_symbol_check(),
        "monte_carlo": monte_carlo(args.samples, args.erasure_probability, args.seed),
    }
    text = json.dumps(report, indent=2, sort_keys=True)
    print(text)
    if args.output:
        args.output.write_text(text + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
