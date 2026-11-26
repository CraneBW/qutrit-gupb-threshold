"""Integer Sylvester tests by fraction-free symmetric elimination."""

from math import isqrt

import numpy as np


def integer_gram(a):
    """Try A = F F^T / scale^2 + strictly diagonally dominant R.

    A fixed-point Cholesky approximation to A-I produces F using integer
    square roots. Every residual entry below is exact. Failure is inconclusive.
    """
    n = len(a)
    scale = 1 << 70
    scale2 = scale * scale
    r = a * scale2
    r[np.diag_indices(n)] -= scale2
    off = [0] * n
    for i in range(n):
        if r[0, 0] <= 0:
            return False
        p = isqrt(r[0, 0])
        col = (r[1:, 0] + p // 2) // p
        rem = r[1:, 0] - p * col
        off[i] += sum(abs(x) for x in rem)
        if r[0, 0] - p * p + scale2 <= off[i]:
            return False
        for j, x in enumerate(rem, i + 1):
            off[j] += abs(x)
        r = r[1:, 1:] - col[:, None] * col[None, :]
    return True


def positive_definite(a):
    """Bareiss pivots are leading principal minors (no pivoting)."""
    a = np.asarray(a, dtype=object)
    if (
        a.ndim != 2
        or a.shape[0] != a.shape[1]
        or not len(a)
        or not np.array_equal(a, a.T)
    ):
        return False
    if len(a) >= 40 and integer_gram(a):
        return True
    pold = 1
    for _ in range(len(a) - 1):
        p = a[0, 0]
        if p <= 0:
            return False
        a = (p * a[1:, 1:] - a[1:, :1] * a[:1, 1:]) // pold
        pold = p
    return bool(a[0, 0] > 0)
