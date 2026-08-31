"""Ground-truth Savin decoder using explicit 256-bit candidate masks."""

from __future__ import annotations

from .affine import channel_mask
from .common import DecodeResult, DecoderSnapshot, FULL_MASK, mask_values
from .field import GF256
from .graph import TannerGraph


def candidate_check_update(
    graph: TannerGraph,
    check: int,
    target_edge: int,
    v2c: list[int] | tuple[int, ...],
    field: GF256,
) -> int:
    possible_sums = 1  # singleton set {0}
    for edge_index in graph.by_check[check]:
        if edge_index == target_edge:
            continue
        edge = graph.edges[edge_index]
        transformed = 0
        for x in mask_values(v2c[edge_index]):
            transformed |= 1 << field.mul(edge.coefficient, x)
        combined = 0
        for left in mask_values(possible_sums):
            for right in mask_values(transformed):
                combined |= 1 << (left ^ right)
        possible_sums = combined
    target = graph.edges[target_edge]
    inverse = field.inv(target.coefficient)
    result = 0
    for value in mask_values(possible_sums):
        result |= 1 << field.mul(inverse, value)
    return result


def decode_candidate_masks(
    graph: TannerGraph,
    symbols: list[int] | tuple[int, ...],
    received_bits: list[int] | tuple[int, ...],
    field: GF256,
    max_iterations: int = 100,
    record_history: bool = True,
) -> DecodeResult:
    channels = tuple(channel_mask(symbols[n], received_bits[n]) for n in range(graph.n_variables))
    v2c = [channels[edge.variable] for edge in graph.edges]
    c2v = [FULL_MASK for _ in graph.edges]
    snapshots: list[DecoderSnapshot] = []
    converged = False
    iterations = 0
    for iteration in range(1, max_iterations + 1):
        new_c2v = [0 for _ in graph.edges]
        for edge in graph.edges:
            new_c2v[edge.index] = candidate_check_update(
                graph, edge.check, edge.index, v2c, field
            )
        new_v2c = [0 for _ in graph.edges]
        for edge in graph.edges:
            message = channels[edge.variable]
            for other in graph.by_variable[edge.variable]:
                if other != edge.index:
                    message &= new_c2v[other]
            new_v2c[edge.index] = message
        posteriors = tuple(
            channels[n] & _mask_intersection(new_c2v[e] for e in graph.by_variable[n])
            for n in range(graph.n_variables)
        )
        if record_history:
            snapshots.append(
                DecoderSnapshot(iteration, tuple(new_v2c), tuple(new_c2v), posteriors)
            )
        iterations = iteration
        if new_v2c == v2c and new_c2v == c2v:
            converged = True
            v2c, c2v = new_v2c, new_c2v
            break
        v2c, c2v = new_v2c, new_c2v
    else:
        posteriors = tuple(
            channels[n] & _mask_intersection(c2v[e] for e in graph.by_variable[n])
            for n in range(graph.n_variables)
        )
    return DecodeResult(
        posteriors,
        iterations,
        converged,
        tuple(snapshots),
        {"field_multiplications": field.mul_count},
    )


def _mask_intersection(masks) -> int:
    result = (1 << 256) - 1
    for mask in masks:
        result &= mask
    return result
