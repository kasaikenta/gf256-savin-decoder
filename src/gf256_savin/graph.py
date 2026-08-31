"""Tanner-graph container shared by all reference decoders."""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class Edge:
    index: int
    check: int
    variable: int
    coefficient: int


class TannerGraph:
    def __init__(self, matrix: list[list[int]]) -> None:
        if not matrix or not matrix[0]:
            raise ValueError("H must be a nonempty rectangular matrix")
        width = len(matrix[0])
        if any(len(row) != width for row in matrix):
            raise ValueError("H must be rectangular")
        if any(not 0 <= value < 256 for row in matrix for value in row):
            raise ValueError("H entries must be uint8 values")
        self.matrix = tuple(tuple(row) for row in matrix)
        self.n_checks = len(matrix)
        self.n_variables = width
        edges: list[Edge] = []
        by_check: list[list[int]] = [[] for _ in range(self.n_checks)]
        by_variable: list[list[int]] = [[] for _ in range(self.n_variables)]
        for m, row in enumerate(matrix):
            for n, coefficient in enumerate(row):
                if coefficient:
                    edge = Edge(len(edges), m, n, coefficient)
                    edges.append(edge)
                    by_check[m].append(edge.index)
                    by_variable[n].append(edge.index)
        self.edges = tuple(edges)
        self.by_check = tuple(tuple(indices) for indices in by_check)
        self.by_variable = tuple(tuple(indices) for indices in by_variable)

    @property
    def n_edges(self) -> int:
        return len(self.edges)

    def syndrome(self, word: list[int] | tuple[int, ...], field) -> tuple[int, ...]:
        if len(word) != self.n_variables:
            raise ValueError("word length does not match H")
        return tuple(
            _xor_all(field.mul(coefficient, word[n]) for n, coefficient in enumerate(row))
            for row in self.matrix
        )


def _xor_all(values) -> int:
    result = 0
    for value in values:
        result ^= value
    return result
