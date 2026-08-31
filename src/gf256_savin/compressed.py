"""Exact basis-compressed Savin decoder for a bit-wise BEC."""

from __future__ import annotations

from .affine import FunctionalSpace, channel_space
from .common import DecodeResult, DecoderSnapshot
from .field import GF256, dual_basis
from .graph import TannerGraph


def compressed_check_update(
    graph: TannerGraph,
    check: int,
    target_edge: int,
    v2c: list[FunctionalSpace] | tuple[FunctionalSpace, ...],
    field: GF256,
    stats: dict[str, int] | None = None,
) -> FunctionalSpace:
    accumulator = FunctionalSpace.full_zero()
    for edge_index in graph.by_check[check]:
        if edge_index == target_edge:
            continue
        edge = graph.edges[edge_index]
        domain = v2c[edge_index].scale_domain(field.inv(edge.coefficient), field)
        accumulator = accumulator.xor_intersection(domain)
        if stats is not None:
            stats["subspace_intersections"] += 1
    target = graph.edges[target_edge]
    return accumulator.scale_domain(target.coefficient, field)


def compressed_check_updates(
    graph: TannerGraph,
    check: int,
    v2c: list[FunctionalSpace] | tuple[FunctionalSpace, ...],
    field: GF256,
    stats: dict[str, int] | None = None,
) -> dict[int, FunctionalSpace]:
    """Return every outgoing message of one check using prefix/suffix intersections."""
    edge_indices = graph.by_check[check]
    transformed = [
        v2c[edge_index].scale_domain(field.inv(graph.edges[edge_index].coefficient), field)
        for edge_index in edge_indices
    ]

    prefix = [FunctionalSpace.full_zero()]
    for domain in transformed:
        prefix.append(prefix[-1].xor_intersection(domain))
        if stats is not None:
            stats["subspace_intersections"] += 1

    suffix = [FunctionalSpace() for _ in range(len(transformed) + 1)]
    suffix[-1] = FunctionalSpace.full_zero()
    for position in range(len(transformed) - 1, -1, -1):
        suffix[position] = transformed[position].xor_intersection(suffix[position + 1])
        if stats is not None:
            stats["subspace_intersections"] += 1

    outputs: dict[int, FunctionalSpace] = {}
    for position, edge_index in enumerate(edge_indices):
        domain = prefix[position].xor_intersection(suffix[position + 1])
        if stats is not None:
            stats["subspace_intersections"] += 1
        outputs[edge_index] = domain.scale_domain(graph.edges[edge_index].coefficient, field)
    return outputs


def compressed_variable_updates(
    graph: TannerGraph,
    variable: int,
    channel: FunctionalSpace,
    c2v: list[FunctionalSpace] | tuple[FunctionalSpace, ...],
) -> tuple[dict[int, FunctionalSpace], FunctionalSpace]:
    """Return every extrinsic output and the posterior using prefix/suffix spans."""
    edge_indices = graph.by_variable[variable]
    prefix = [channel.copy()]
    for edge_index in edge_indices:
        prefix.append(FunctionalSpace.span((prefix[-1], c2v[edge_index])))

    suffix = [FunctionalSpace() for _ in range(len(edge_indices) + 1)]
    for position in range(len(edge_indices) - 1, -1, -1):
        suffix[position] = FunctionalSpace.span((c2v[edge_indices[position]], suffix[position + 1]))

    outputs = {
        edge_index: FunctionalSpace.span((prefix[position], suffix[position + 1]))
        for position, edge_index in enumerate(edge_indices)
    }
    return outputs, prefix[-1]


def decode_compressed(
    graph: TannerGraph,
    symbols: list[int] | tuple[int, ...],
    received_bits: list[int] | tuple[int, ...],
    field: GF256,
    max_iterations: int = 100,
    record_history: bool = True,
) -> DecodeResult:
    dual = dual_basis(field)
    channels = tuple(channel_space(symbols[n], received_bits[n], dual) for n in range(graph.n_variables))
    v2c = [channels[edge.variable].copy() for edge in graph.edges]
    c2v = [FunctionalSpace() for _ in graph.edges]
    snapshots: list[DecoderSnapshot] = []
    stats = {"rank_insertions": 0, "subspace_intersections": 0}
    converged = False
    iterations = 0
    for iteration in range(1, max_iterations + 1):
        new_c2v = [FunctionalSpace() for _ in graph.edges]
        for check in range(graph.n_checks):
            for edge_index, message in compressed_check_updates(graph, check, v2c, field, stats).items():
                new_c2v[edge_index] = message

        new_v2c = [FunctionalSpace() for _ in graph.edges]
        posterior_list: list[FunctionalSpace] = []
        for variable in range(graph.n_variables):
            outputs, posterior = compressed_variable_updates(graph, variable, channels[variable], new_c2v)
            for edge_index, message in outputs.items():
                new_v2c[edge_index] = message
            posterior_list.append(posterior)
        posterior_spaces = tuple(posterior_list)
        posteriors = tuple(space.candidate_mask(field) for space in posterior_spaces)
        if record_history:
            snapshots.append(
                DecoderSnapshot(
                    iteration,
                    tuple(space.candidate_mask(field) for space in new_v2c),
                    tuple(space.candidate_mask(field) for space in new_c2v),
                    posteriors,
                )
            )
        iterations = iteration
        if new_v2c == v2c and new_c2v == c2v:
            converged = True
            v2c, c2v = new_v2c, new_c2v
            break
        v2c, c2v = new_v2c, new_c2v
    else:
        posterior_spaces = tuple(
            FunctionalSpace.span([channels[n], *(c2v[e] for e in graph.by_variable[n])])
            for n in range(graph.n_variables)
        )
        posteriors = tuple(space.candidate_mask(field) for space in posterior_spaces)
    stats["rank_insertions"] = sum(space.insertions for space in (*channels, *v2c, *c2v))
    stats["field_multiplications"] = field.mul_count
    return DecodeResult(posteriors, iterations, converged, tuple(snapshots), stats)
