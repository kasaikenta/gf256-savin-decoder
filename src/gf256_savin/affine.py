"""RREF representation of known trace functionals and affine candidates."""

from __future__ import annotations

from dataclasses import dataclass, field as dataclass_field
from typing import Iterable

from .field import GF256


class InconsistentMessage(ValueError):
    """Raised when the same trace coefficient is forced to both bit values."""


def _highest_bit(value: int) -> int:
    return value.bit_length() - 1


def _nullspace(rows: list[int], ncols: int) -> list[int]:
    """RREF/nullspace of a packed binary matrix, with one int per equation."""
    work = [row for row in rows if row]
    pivots: list[int] = []
    rank = 0
    for col in range(ncols):
        pivot = next((r for r in range(rank, len(work)) if (work[r] >> col) & 1), None)
        if pivot is None:
            continue
        work[rank], work[pivot] = work[pivot], work[rank]
        for r in range(len(work)):
            if r != rank and ((work[r] >> col) & 1):
                work[r] ^= work[rank]
        pivots.append(col)
        rank += 1
        if rank == len(work):
            break
    free = [col for col in range(ncols) if col not in pivots]
    result: list[int] = []
    for free_col in free:
        vector = 1 << free_col
        for row_index, pivot_col in enumerate(pivots):
            if (work[row_index] >> free_col) & 1:
                vector |= 1 << pivot_col
        result.append(vector)
    return result


@dataclass
class FunctionalSpace:
    """A subspace K of trace coefficients together with a linear f: K -> F2.

    Rows are maintained in a unique reduced row-echelon form using the highest
    set bit as pivot.  ``rows[p] == (a,b)`` means pivot p and f(a)=b.
    """

    rows: dict[int, tuple[int, int]] = dataclass_field(default_factory=dict)
    insertions: int = 0

    @property
    def rank(self) -> int:
        return len(self.rows)

    @property
    def basis(self) -> tuple[tuple[int, int], ...]:
        return tuple(self.rows[p] for p in sorted(self.rows, reverse=True))

    def copy(self) -> "FunctionalSpace":
        return FunctionalSpace(dict(self.rows), self.insertions)

    def insert(self, coefficient: int, value: int) -> bool:
        if not 0 <= coefficient < 256 or value not in (0, 1):
            raise ValueError("row must be a uint8 coefficient and one bit")
        a = coefficient
        b = value
        for pivot in sorted(self.rows, reverse=True):
            if (a >> pivot) & 1:
                row_a, row_b = self.rows[pivot]
                a ^= row_a
                b ^= row_b
        if a == 0:
            if b:
                raise InconsistentMessage("dependent trace equation has conflicting value")
            return False
        pivot = _highest_bit(a)
        for old_pivot, (row_a, row_b) in list(self.rows.items()):
            if (row_a >> pivot) & 1:
                self.rows[old_pivot] = (row_a ^ a, row_b ^ b)
        self.rows[pivot] = (a, b)
        self.insertions += 1
        return True

    def contains(self, coefficient: int) -> bool:
        try:
            self.evaluate(coefficient)
        except KeyError:
            return False
        return True

    def evaluate(self, coefficient: int) -> int:
        a = coefficient
        result = 0
        for pivot in sorted(self.rows, reverse=True):
            if (a >> pivot) & 1:
                row_a, row_b = self.rows[pivot]
                a ^= row_a
                result ^= row_b
        if a:
            raise KeyError(f"coefficient 0x{coefficient:02x} is outside the known subspace")
        return result

    def extend(self, other: "FunctionalSpace") -> None:
        for coefficient, value in other.basis:
            self.insert(coefficient, value)

    @classmethod
    def span(cls, spaces: Iterable["FunctionalSpace"]) -> "FunctionalSpace":
        result = cls()
        for space in spaces:
            result.extend(space)
        return result

    @classmethod
    def full_zero(cls) -> "FunctionalSpace":
        result = cls()
        for t in range(8):
            result.insert(1 << t, 0)
        return result

    def scale_domain(self, scalar: int, field: GF256) -> "FunctionalSpace":
        if scalar == 0:
            raise ValueError("domain scaling must be invertible")
        result = FunctionalSpace()
        for coefficient, value in self.basis:
            result.insert(field.mul(scalar, coefficient), value)
        return result

    def xor_intersection(self, other: "FunctionalSpace") -> "FunctionalSpace":
        """Intersect domains and XOR the two value maps on that intersection.

        The intersection basis is obtained from a nullspace of at most an
        8-by-16 binary matrix; no field-element enumeration is used.
        """
        left = [coefficient for coefficient, _ in self.basis]
        right = [coefficient for coefficient, _ in other.basis]
        nleft = len(left)
        ncols = nleft + len(right)
        equations: list[int] = []
        for bit in range(8):
            row = 0
            for col, vector in enumerate(left):
                row |= ((vector >> bit) & 1) << col
            for offset, vector in enumerate(right):
                row |= ((vector >> bit) & 1) << (nleft + offset)
            equations.append(row)
        result = FunctionalSpace()
        for relation in _nullspace(equations, ncols):
            vector = 0
            for col, basis_vector in enumerate(left):
                if (relation >> col) & 1:
                    vector ^= basis_vector
            if vector:
                result.insert(vector, self.evaluate(vector) ^ other.evaluate(vector))
        return result

    def domain_intersection(self, other: "FunctionalSpace") -> "FunctionalSpace":
        """Intersect domains, retaining this object's value map."""
        zero_other = FunctionalSpace()
        for coefficient, _ in other.basis:
            zero_other.insert(coefficient, 0)
        combined = self.xor_intersection(zero_other)
        return combined

    def candidate_mask(self, field: GF256) -> int:
        mask = 0
        for x in range(256):
            if all(field.trace_product(a, x) == b for a, b in self.basis):
                mask |= 1 << x
        return mask

    def unique_symbol(self, field: GF256) -> int | None:
        if self.rank != 8:
            return None
        mask = self.candidate_mask(field)
        if mask == 0 or mask & (mask - 1):
            raise InconsistentMessage("full-rank functional space is not a singleton")
        return mask.bit_length() - 1

    def __eq__(self, other: object) -> bool:
        return isinstance(other, FunctionalSpace) and self.basis == other.basis


def channel_space(
    symbol: int,
    received_bits: int,
    dual: tuple[int, ...],
) -> FunctionalSpace:
    """Build K_ch; bit t of ``received_bits`` says coordinate t was received."""
    result = FunctionalSpace()
    for t in range(8):
        if (received_bits >> t) & 1:
            result.insert(dual[t], (symbol >> t) & 1)
    return result


def channel_mask(symbol: int, received_bits: int) -> int:
    result = 0
    for x in range(256):
        if ((x ^ symbol) & received_bits) == 0:
            result |= 1 << x
    return result
