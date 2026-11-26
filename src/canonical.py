"""Exact projective triangle cover, using polar Bernstein coefficients of degree two."""

import json
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from functools import lru_cache

import numpy as np

from src.exact import positive_definite
from src.model import CERT, DEN, IDENTITY, P, blocks

PAIRS = tuple(combinations_with_replacement(range(3), 2))


def rayleigh(cut, u, v):
    b = blocks(P, cut)
    u, v = np.array(u, dtype=object), np.array(v, dtype=object)
    m = sum(u[i] * u[j] * b[i, j] for i in range(3) for j in range(3))
    return Q(v @ m @ v, DEN * (v @ v) * (u @ u))


def faces():
    for pivot in range(3):

        def point(s, t):
            v = [s, t]
            v.insert(pivot, 1)
            return tuple(v)

        a, b, c, d = (point(-1, -1), point(1, -1), point(1, 1), point(-1, 1))
        yield pivot, (a, b, c)
        yield pivot, (a, c, d)


def children(tri):
    a, b, c = tri

    def add(x, y):
        return tuple(i + j for i, j in zip(x, y))

    ab, bc, ca = add(a, b), add(b, c), add(c, a)
    return ((add(a, a), ab, ca), (ab, add(b, b), bc), (ca, bc, add(c, c)), (ab, bc, ca))


def cover(cut, level, box=None, max_depth=145):
    """Every terminal triangle proves strict positivity or lies entirely in box."""
    b = blocks(level.denominator * P - level.numerator * DEN * IDENTITY, cut)

    @lru_cache(maxsize=32000)
    def good(a, c):
        m = sum(
            (a[i] * c[j] + (a[j] * c[i] if i != j else 0)) * b[i, j] for i, j in PAIRS
        )
        return positive_definite(m)

    count = [0, 0, 0]  # positive leaves, boxed leaves, maximum depth

    def visit(pivot, tri, depth):
        count[2] = max(count[2], depth)
        if box and pivot == box[0]:
            dims = [i for i in range(3) if i != pivot]
            if all(
                box[1 + 2 * j] * v[pivot] <= v[dims[j]] <= box[2 + 2 * j] * v[pivot]
                for j in range(2)
                for v in tri
            ):
                count[1] += 1
                return
        if all(good(*sorted((tri[i], tri[j]))) for i, j in PAIRS):
            count[0] += 1
            return
        if depth >= max_depth:
            raise ValueError(f"uncovered triangle at depth {depth}: {tri}")
        for t in children(tri):
            visit(pivot, t, depth + 1)

    for pivot, tri in faces():
        visit(pivot, tri, 0)
    return count


def verify(doc, cut):
    u, v = doc["u"], doc["v"]
    if (
        doc["cut"] != cut
        or len(u) != 3
        or len(v) != 9
        or any(type(z) is not int for z in u + v)
        or not any(u)
        or not any(v)
    ):
        raise ValueError("invalid projective ray")
    upper, lower = Q(doc["upper"]), Q(doc["lower"])
    if not (0 < lower < upper and rayleigh(cut, u, v) <= upper):
        raise ValueError("bad Rayleigh bracket")
    if cover(cut, lower) != doc["cover"]:
        raise ValueError("cover mismatch")
    return lower, upper


if __name__ == "__main__":
    for cut, record in enumerate(json.loads((CERT / "canonical.json").read_text())):
        print("ABC"[cut], *verify(record, cut))
