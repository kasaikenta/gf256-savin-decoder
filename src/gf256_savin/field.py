"""Small, explicit GF(2^8) implementation.

Elements are Python integers in ``range(256)`` and therefore have the same
representation as ``uint8_t``.  Bit t is the coefficient of x^t in the
polynomial basis.  Arithmetic is reduced modulo x^8+x^4+x^3+x+1 (0x11b).
"""

from __future__ import annotations

from dataclasses import dataclass, field as dataclass_field


@dataclass(slots=True)
class GF256:
    modulus: int = 0x11B
    mul_count: int = 0
    _trace_masks: tuple[int, ...] | None = dataclass_field(default=None, init=False, repr=False)

    def add(self, a: int, b: int) -> int:
        return a ^ b

    sub = add

    def mul(self, a: int, b: int) -> int:
        if not 0 <= a < 256 or not 0 <= b < 256:
            raise ValueError("GF(256) operands must be uint8 values")
        self.mul_count += 1
        result = 0
        x = a
        y = b
        reduction = self.modulus & 0xFF
        for _ in range(8):
            if y & 1:
                result ^= x
            carry = x & 0x80
            x = (x << 1) & 0xFF
            if carry:
                x ^= reduction
            y >>= 1
        return result

    def pow(self, a: int, exponent: int) -> int:
        if exponent < 0:
            return self.pow(self.inv(a), -exponent)
        result = 1
        base = a
        while exponent:
            if exponent & 1:
                result = self.mul(result, base)
            base = self.mul(base, base)
            exponent >>= 1
        return result

    def inv(self, a: int) -> int:
        if a == 0:
            raise ZeroDivisionError("zero has no multiplicative inverse")
        return self.pow(a, 254)

    def div(self, a: int, b: int) -> int:
        return self.mul(a, self.inv(b))

    def trace(self, a: int) -> int:
        """Absolute trace GF(2^8) -> GF(2), returned as integer 0 or 1."""
        total = 0
        power = a
        for _ in range(8):
            total ^= power
            power = self.mul(power, power)
        if total not in (0, 1):
            raise ArithmeticError("absolute trace did not land in GF(2)")
        return total

    def trace_product(self, coefficient: int, symbol: int) -> int:
        """Evaluate Tr(coefficient*symbol) through its binary linear form."""
        if self._trace_masks is None:
            masks = []
            for a in range(256):
                mask = 0
                for t in range(8):
                    mask |= self.trace(self.mul(a, 1 << t)) << t
                masks.append(mask)
            self._trace_masks = tuple(masks)
        return (self._trace_masks[coefficient] & symbol).bit_count() & 1

    def reset_counters(self) -> None:
        self.mul_count = 0


def _binary_inverse(rows: list[int], width: int) -> list[int]:
    """Invert a binary matrix whose rows are packed in low ``width`` bits."""
    augmented = [row | (1 << (width + i)) for i, row in enumerate(rows)]
    for col in range(width):
        pivot = next((r for r in range(col, width) if (augmented[r] >> col) & 1), None)
        if pivot is None:
            raise ValueError("singular binary matrix")
        augmented[col], augmented[pivot] = augmented[pivot], augmented[col]
        for r in range(width):
            if r != col and ((augmented[r] >> col) & 1):
                augmented[r] ^= augmented[col]
    mask = (1 << width) - 1
    return [(row >> width) & mask for row in augmented]


def polynomial_basis() -> tuple[int, ...]:
    return tuple(1 << t for t in range(8))


def dual_basis(field: GF256, basis: tuple[int, ...] | None = None) -> tuple[int, ...]:
    """Return the trace-dual of an arbitrary binary basis of GF(256)."""
    beta = polynomial_basis() if basis is None else basis
    if len(beta) != 8:
        raise ValueError("a GF(256) binary basis must have eight elements")
    gram_rows = []
    for r in range(8):
        row = 0
        for t in range(8):
            row |= field.trace(field.mul(beta[r], beta[t])) << t
        gram_rows.append(row)
    inverse_rows = _binary_inverse(gram_rows, 8)
    dual = []
    for s in range(8):
        value = 0
        for r in range(8):
            if (inverse_rows[s] >> r) & 1:
                value ^= beta[r]
        dual.append(value)
    return tuple(dual)
