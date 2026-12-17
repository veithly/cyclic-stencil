"""Exact lower enclosures for shifted sums of a smooth periodic function."""

from dataclasses import dataclass
from fractions import Fraction as F
from typing import Iterable


def _q(x):
    if type(x) not in (F, int):
        raise TypeError("pass exact int or Fraction values")
    return F(x)


@dataclass(frozen=True)
class Enclosure:
    """Value bound, weakest grid index and the two interpolation debits."""
    lower: F
    index: int
    shift_error: F
    sweep_error: F
    samples: tuple[F, ...]


def enclose(samples: Iterable, terms: Iterable[tuple], curvature) -> Enclosure:
    """Each term is (shift in turns, nonnegative weight).

    Input samples[i] must bound f(i/N) from below for a one-periodic C²
    function f, and curvature must bound |f''| throughout, in turn units.
    The caller is responsible for validating both assumptions.
    """
    y = tuple(map(_q, samples))
    n = len(y)
    if n < 2:
        raise ValueError("at least two samples required")
    c = _q(curvature)
    if c < 0:
        raise ValueError("curvature must be nonnegative")
    hist = [F(0)] * n
    local = F(0)
    for shift, weight in terms:
        w = _q(weight)
        if w < 0:
            raise ValueError("negative weights require upper samples")
        a = _q(shift) * n
        j = a // 1
        b = a - j
        hist[j % n] += w * (1 - b)
        hist[(j + 1) % n] += w * b
        local += w * b * (1 - b)
    active = [(i, v) for i, v in enumerate(hist) if v]
    grid = tuple(sum((v*y[(j+i) % n] for i, v in active), F(0)) for j in range(n))
    ix = grid.index(min(grid))
    shift_error = c*local/(2*n*n)
    sweep_error = c*sum(hist)/(8*n*n)
    return Enclosure(grid[ix]-shift_error-sweep_error, ix, shift_error, sweep_error, grid)
