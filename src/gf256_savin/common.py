"""Shared result types and support utilities."""

from __future__ import annotations

from dataclasses import dataclass


FULL_MASK = (1 << 256) - 1


def mask_values(mask: int):
    while mask:
        low = mask & -mask
        yield low.bit_length() - 1
        mask ^= low


def singleton_mask(value: int) -> int:
    return 1 << value


@dataclass(frozen=True)
class DecoderSnapshot:
    iteration: int
    v2c_supports: tuple[int, ...]
    c2v_supports: tuple[int, ...]
    posteriors: tuple[int, ...]


@dataclass
class DecodeResult:
    posteriors: tuple[int, ...]
    iterations: int
    converged: bool
    snapshots: tuple[DecoderSnapshot, ...]
    stats: dict[str, int | float]

    @property
    def success(self) -> bool:
        return all(mask != 0 and not (mask & (mask - 1)) for mask in self.posteriors)


def residual_bit_erasures(posteriors: tuple[int, ...]) -> int:
    """Number of binary coordinates not fixed by the posterior support."""
    total = 0
    for mask in posteriors:
        values = tuple(mask_values(mask))
        if not values:
            return 8 * len(posteriors)
        for bit in range(8):
            seen = {(value >> bit) & 1 for value in values}
            total += len(seen) > 1
    return total
