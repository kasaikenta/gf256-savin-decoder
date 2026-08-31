"""Probability-domain exact nonbinary SPA reference for q=256.

This module performs the full q-component sum-product updates.  It does not use
the binary image.  The algorithm is exact SPA, while its probability arithmetic
uses binary64.  In the tested BEC regime every normalized message is uniform on
an affine support, so all nonzero probabilities are dyadic and exactly
representable at the tested degrees and iteration counts.  The tests compare
support; the mathematical support argument itself does not rely on binary64.
"""

from __future__ import annotations

from .affine import channel_mask
from .common import DecodeResult, DecoderSnapshot
from .field import GF256
from .graph import TannerGraph


Distribution = tuple[float, ...]


def _uniform(mask: int) -> Distribution:
    size = mask.bit_count()
    return tuple((1.0 / size) if (mask >> x) & 1 else 0.0 for x in range(256))


def _normalize(values: list[float]) -> Distribution:
    total = sum(values)
    if total == 0.0:
        return tuple(values)
    return tuple(value / total for value in values)


def _support(distribution: Distribution) -> int:
    mask = 0
    for x, value in enumerate(distribution):
        if value > 0.0:
            mask |= 1 << x
    return mask


def _xor_convolution(left: Distribution, right: Distribution) -> Distribution:
    result = [0.0] * 256
    left_support = [x for x, value in enumerate(left) if value]
    right_support = [x for x, value in enumerate(right) if value]
    for x in left_support:
        for y in right_support:
            result[x ^ y] += left[x] * right[y]
    return _normalize(result)


def spa_check_update(
    graph: TannerGraph,
    check: int,
    target_edge: int,
    v2c: list[Distribution] | tuple[Distribution, ...],
    field: GF256,
) -> Distribution:
    accumulated: Distribution = tuple([1.0] + [0.0] * 255)
    for edge_index in graph.by_check[check]:
        if edge_index == target_edge:
            continue
        edge = graph.edges[edge_index]
        transformed = [0.0] * 256
        for x, probability in enumerate(v2c[edge_index]):
            transformed[field.mul(edge.coefficient, x)] += probability
        accumulated = _xor_convolution(accumulated, tuple(transformed))
    target = graph.edges[target_edge]
    outgoing = [0.0] * 256
    for x in range(256):
        outgoing[x] = accumulated[field.mul(target.coefficient, x)]
    return _normalize(outgoing)


def decode_exact_spa(
    graph: TannerGraph,
    symbols: list[int] | tuple[int, ...],
    received_bits: list[int] | tuple[int, ...],
    field: GF256,
    max_iterations: int = 100,
    record_history: bool = True,
) -> DecodeResult:
    channels = tuple(_uniform(channel_mask(symbols[n], received_bits[n])) for n in range(graph.n_variables))
    v2c = [channels[edge.variable] for edge in graph.edges]
    uninformative = tuple([1.0 / 256] * 256)
    c2v: list[Distribution] = [uninformative for _ in graph.edges]
    snapshots: list[DecoderSnapshot] = []
    converged = False
    iterations = 0
    posteriors = tuple(channel_mask(symbols[n], received_bits[n]) for n in range(graph.n_variables))
    for iteration in range(1, max_iterations + 1):
        new_c2v = [spa_check_update(graph, edge.check, edge.index, v2c, field) for edge in graph.edges]
        new_v2c: list[Distribution] = []
        for edge in graph.edges:
            values = list(channels[edge.variable])
            for other in graph.by_variable[edge.variable]:
                if other != edge.index:
                    values = [values[x] * new_c2v[other][x] for x in range(256)]
            new_v2c.append(_normalize(values))
        posteriors_list = []
        for n in range(graph.n_variables):
            values = list(channels[n])
            for edge_index in graph.by_variable[n]:
                values = [values[x] * new_c2v[edge_index][x] for x in range(256)]
            posteriors_list.append(_support(_normalize(values)))
        posteriors = tuple(posteriors_list)
        current_v_supports = tuple(_support(message) for message in new_v2c)
        current_c_supports = tuple(_support(message) for message in new_c2v)
        if record_history:
            snapshots.append(
                DecoderSnapshot(iteration, current_v_supports, current_c_supports, posteriors)
            )
        iterations = iteration
        if (
            current_v_supports == tuple(_support(message) for message in v2c)
            and current_c_supports == tuple(_support(message) for message in c2v)
        ):
            converged = True
            v2c, c2v = new_v2c, new_c2v
            break
        v2c, c2v = new_v2c, new_c2v
    return DecodeResult(posteriors, iterations, converged, tuple(snapshots), {"field_multiplications": field.mul_count})
