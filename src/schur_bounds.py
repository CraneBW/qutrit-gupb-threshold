"""Independent contact Hessians from the differentiated constrained minimum.

Reconstruct contractions directly from local factors, and enclose an inverse
using a midpoint preconditioner and a geometric series in the row-sum norm.
"""

from fractions import Fraction as Q
import numpy as np
from sympy import Matrix

from src.contact import Interval, S, ZERO, ONE
from src.exact import positive_definite
from src.model import DEN, NORMS, TABLE


def constant(x):
    return Interval.bounds(x, x)


def curvature(k, contact, canonical):
    pivot, last = contact["pivot"], contact["last"]
    free = [i for i in range(3) if i != pivot]
    bounds = list(map(Q, contact["bounds"]))
    x = [Interval.bounds(bounds[i], bounds[i + 1]) for i in (0, 2)]
    x.insert(pivot, ONE)
    r = Interval.bounds(Q(canonical["lower"]) * DEN, Q(canonical["upper"]) * DEN)
    weight = [
        sum((v * v for v in x), ZERO),
        x[free[0]] * constant(2),
        x[free[1]] * constant(2),
        constant(2),
        ZERO,
        constant(2),
    ]
    mat = [
        np.array(
            [[-z * r if i == j else ZERO for j in range(9)] for i in range(9)],
            dtype=object,
        )
        for z in weight
    ]
    for norm, local in zip(NORMS, TABLE):
        a = local[k]
        other = [row for i, row in enumerate(local) if i != k]
        v = np.kron(*other).tolist()
        uv = sum((constant(c) * z for c, z in zip(a, x)), ZERO)
        h, g = a[free[0]], a[free[1]]
        coeff = [
            uv * uv,
            constant(2 * h) * uv,
            constant(2 * g) * uv,
            constant(2 * h * h),
            constant(2 * h * g),
            constant(2 * g * g),
        ]
        for i in range(9):
            for j in range(9):
                n = (DEN // norm) * v[i] * v[j]
                if n:
                    for m, c in zip(mat, coeff):
                        m[i, j] = m[i, j] + constant(n) * c
    minor = [i for i in range(9) if i != last]
    block = mat[0][np.ix_(minor, minor)]
    twice = np.array([[v.lo + v.hi for v in line] for line in block], dtype=object)
    if not positive_definite(twice):
        raise ValueError("midpoint has a nonpositive pivot")
    center = Matrix(twice.tolist()).inv() * (2 * S)
    approx = np.array(
        [
            [constant(Q(int(center[i, j].p), int(center[i, j].q))) for j in range(8)]
            for i in range(8)
        ],
        dtype=object,
    )
    ident = np.array(
        [[ONE if i == j else ZERO for j in range(8)] for i in range(8)], dtype=object
    )

    def norm_inf(m):
        return Q(max(sum(max(abs(z.lo), abs(z.hi)) for z in row) for row in m), S)

    theta = norm_inf(ident - approx @ block)
    if theta >= 1:
        raise ValueError("geometric inverse enclosure failed")
    radius = norm_inf(approx) * theta / (1 - theta)
    inv = approx + Interval.bounds(-radius, radius)
    z = np.empty(9, dtype=object)
    z[last] = ONE
    z[minor] = -(inv @ mat[0][minor, last])
    first = [(m @ z)[minor] for m in mat[1:3]]
    hess = [
        z @ m @ z - constant(2) * (first[i] @ inv @ first[j])
        for m, (i, j) in zip(mat[3:], ((0, 0), (0, 1), (1, 1)))
    ]
    det = hess[0] * hess[2] - hess[1] * hess[1]
    if hess[0].lo <= 0 or det.lo <= 0:
        raise ValueError("Schur curvature is not certified")
    return Q(hess[0].lo, S), Q(det.lo, S)
