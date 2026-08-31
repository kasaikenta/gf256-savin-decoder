"""Slow 255-auxiliary-bit Savin reference decoder.

Index a stores alpha_a=Tr(aX); -1 means erased.  Closure explicitly applies
alpha_(a+b)=alpha_a XOR alpha_b, so this is intentionally not compressed.
"""

from __future__ import annotations

from .affine import InconsistentMessage
from .common import DecodeResult, DecoderSnapshot
from .field import GF256, dual_basis
from .graph import TannerGraph


Expanded = tuple[int, ...]


def close_expanded(seed: list[int] | tuple[int, ...]) -> Expanded:
    if len(seed) != 256:
        raise ValueError("expanded message must have indices 0..255")
    values = list(seed)
    if values[0] not in (-1, 0):
        raise InconsistentMessage("alpha_0 must be zero")
    values[0] = 0
    known = [a for a, value in enumerate(values) if value != -1]
    position = 0
    while position < len(known):
        a = known[position]
        for b in known[: position + 1]:
            coefficient = a ^ b
            value = values[a] ^ values[b]
            if values[coefficient] == -1:
                values[coefficient] = value
                known.append(coefficient)
            elif values[coefficient] != value:
                raise InconsistentMessage("expanded simplex closure found a contradiction")
        position += 1
    return tuple(values)


def expanded_channel(symbol: int, received: int, dual: tuple[int, ...]) -> Expanded:
    values = [-1] * 256
    values[0] = 0
    for t in range(8):
        if (received >> t) & 1:
            values[dual[t]] = (symbol >> t) & 1
    return close_expanded(values)


def merge_expanded(messages) -> Expanded:
    values = [-1] * 256
    values[0] = 0
    for message in messages:
        for a, bit in enumerate(message):
            if bit == -1:
                continue
            if values[a] not in (-1, bit):
                raise InconsistentMessage("variable-node expanded messages conflict")
            values[a] = bit
    return close_expanded(values)


def expanded_check_update(
    graph: TannerGraph,
    check: int,
    target_edge: int,
    v2c: list[Expanded] | tuple[Expanded, ...],
    field: GF256,
) -> Expanded:
    target = graph.edges[target_edge]
    inverse_target = field.inv(target.coefficient)
    result = [-1] * 256
    result[0] = 0
    for a in range(1, 256):
        u = field.mul(a, inverse_target)
        value = 0
        available = True
        for edge_index in graph.by_check[check]:
            if edge_index == target_edge:
                continue
            edge = graph.edges[edge_index]
            coefficient = field.mul(u, edge.coefficient)
            bit = v2c[edge_index][coefficient]
            if bit == -1:
                available = False
                break
            value ^= bit
        if available:
            result[a] = value
    return close_expanded(result)


def expanded_candidate_mask(message: Expanded, field: GF256) -> int:
    mask = 0
    for x in range(256):
        if all(bit == -1 or field.trace_product(a, x) == bit for a, bit in enumerate(message)):
            mask |= 1 << x
    return mask


def decode_expanded(
    graph: TannerGraph,
    symbols: list[int] | tuple[int, ...],
    received_bits: list[int] | tuple[int, ...],
    field: GF256,
    max_iterations: int = 100,
    record_history: bool = True,
) -> DecodeResult:
    dual = dual_basis(field)
    channels = tuple(expanded_channel(symbols[n], received_bits[n], dual) for n in range(graph.n_variables))
    v2c = [channels[edge.variable] for edge in graph.edges]
    unknown = tuple([0] + [-1] * 255)
    c2v = [unknown for _ in graph.edges]
    snapshots: list[DecoderSnapshot] = []
    converged = False
    iterations = 0
    for iteration in range(1, max_iterations + 1):
        new_c2v = [
            expanded_check_update(graph, edge.check, edge.index, v2c, field)
            for edge in graph.edges
        ]
        new_v2c = [
            merge_expanded(
                [channels[edge.variable], *(new_c2v[e] for e in graph.by_variable[edge.variable] if e != edge.index)]
            )
            for edge in graph.edges
        ]
        posterior_messages = tuple(
            merge_expanded([channels[n], *(new_c2v[e] for e in graph.by_variable[n])])
            for n in range(graph.n_variables)
        )
        posteriors = tuple(expanded_candidate_mask(message, field) for message in posterior_messages)
        if record_history:
            snapshots.append(
                DecoderSnapshot(
                    iteration,
                    tuple(expanded_candidate_mask(message, field) for message in new_v2c),
                    tuple(expanded_candidate_mask(message, field) for message in new_c2v),
                    posteriors,
                )
            )
        iterations = iteration
        if new_v2c == v2c and new_c2v == c2v:
            converged = True
            v2c, c2v = new_v2c, new_c2v
            break
        v2c, c2v = new_v2c, new_c2v
    return DecodeResult(posteriors, iterations, converged, tuple(snapshots), {"field_multiplications": field.mul_count})
