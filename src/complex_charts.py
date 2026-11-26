"""Exact CP² chart certificate for arbitrary real symmetric integer numerators.

Strict block positivity implies termination without a preset depth cap. The
symmetric-extension certificates are faster for the near-boundary witnesses.
"""

from itertools import combinations_with_replacement, product

import numpy as np

from src.exact import positive_definite
from src.model import blocks


def real_contraction(b, x, y):
    """Realification of the 9-dimensional Hermitian contraction at x+iy."""
    x, y = np.array(x, dtype=object), np.array(y, dtype=object)
    re = sum(
        (x[i] * x[j] + y[i] * y[j]) * b[i, j] for i, j in product(range(3), repeat=2)
    )
    im = sum(
        (x[i] * y[j] - y[i] * x[j]) * b[i, j] for i, j in product(range(3), repeat=2)
    )
    return np.block([[re, -im], [im, re]])


def covers_strict(w, cut, max_depth):
    """Return the number of certified leaves. Exhausting the cap is inconclusive."""
    b = blocks(w, cut)
    if not np.array_equal(w, w.T):
        raise ValueError("witness must be symmetric")

    def split_point(pivot, fixed, free):
        x = [free[0], free[1]]
        y = [free[2], free[3]]
        x.insert(pivot, fixed)
        y.insert(pivot, 0)
        return x, y

    def cell(pivot, fixed, low, depth):
        corners = [
            tuple(a + 2 * i for a, i in zip(low, bits))
            for bits in product(range(2), repeat=4)
        ]
        points = [split_point(pivot, fixed, c) for c in corners]
        h = [real_contraction(b, x, y) for x, y in points]
        for i, j in combinations_with_replacement(range(16), 2):
            if i == j:
                coefficient = h[i]
            else:
                xi, yi = points[i]
                xj, yj = points[j]
                dx = [a - b for a, b in zip(xi, xj)]
                dy = [a - b for a, b in zip(yi, yj)]
                coefficient = h[i] + h[j] - real_contraction(b, dx, dy)
            if not positive_definite(coefficient):
                if depth == max_depth:
                    raise ValueError("depth exhausted before a strict certificate")
                return sum(
                    cell(
                        pivot,
                        2 * fixed,
                        tuple(2 * a + 2 * i for a, i in zip(low, bits)),
                        depth + 1,
                    )
                    for bits in product(range(2), repeat=4)
                )
        return 1

    return sum(cell(p, 1, (-1,) * 4, 0) for p in range(3))
