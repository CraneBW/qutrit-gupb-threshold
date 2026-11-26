"""Bounded-height algebraic exclusion by an independently checkable lattice basis."""

import json
from fractions import Fraction as Q
from math import isqrt

from src.model import CERT


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def gs(basis):
    ortho, norms, mus = [], [], []
    for v in basis:
        w = list(map(Q, v))
        mu = []
        for b, n in zip(ortho, norms):
            m = dot(v, b) / n
            mu.append(m)
            w = [i - m * j for i, j in zip(w, b)]
        ortho.append(w)
        norms.append(dot(w, w))
        mus.append(mu)
    return mus, norms


def reduced(rows):
    b = [v.copy() for v in rows]
    k = 1
    while k < len(b):
        mu, _ = gs(b)
        for j in reversed(range(k)):
            n = round(mu[k][j])
            if n:
                b[k] = [x - n * y for x, y in zip(b[k], b[j])]
                mu[k][:j] = [x - n * y for x, y in zip(mu[k][:j], mu[j])]
        mu, norm = gs(b)
        if norm[k] >= (Q(3, 4) - mu[k][k - 1] ** 2) * norm[k - 1]:
            k += 1
        else:
            b[k], b[k - 1] = b[k - 1], b[k]
            k = max(k - 1, 1)
    return [row[:-1] for row in b]


def lattice(lo, hi, scale, degree):
    r = (lo + hi) / 2
    if not -1 <= lo <= hi <= 1:
        raise ValueError("root enclosure outside unit interval")
    last = [round(scale * r**i) for i in range(degree + 1)]
    error = sum(abs(scale * r**i - last[i]) for i in range(degree + 1))
    error += scale * (hi - lo) / 2 * (degree * (degree + 1) // 2)
    return last, degree + 1 + error**2


def height(lo, hi, scale, transform):
    from sympy import Matrix

    d = len(transform) - 1
    if any(
        len(row) != d + 1 or any(type(c) is not int for c in row) for row in transform
    ):
        raise ValueError("malformed lattice basis")
    if abs(Matrix(transform).det()) != 1:
        raise ValueError("lattice change is not unimodular")
    last, bound = lattice(lo, hi, scale, d)
    b = [row + [dot(row, last)] for row in transform]
    limit = min(gs(b)[1]) / bound
    # Strict inequality is required, also for an integral perfect square.
    return isqrt((limit.numerator - 1) // limit.denominator)


def targets():
    canon = json.loads((CERT / "canonical.json").read_text())
    contacts = json.loads((CERT / "contacts.json").read_text())
    for k, (r, c) in enumerate(zip(canon, contacts)):
        yield k, "epsilon", Q(r["lower"]), Q(r["upper"]), 10**49
        for j in range(2):
            yield (
                k,
                "local" + str(j),
                Q(c["bounds"][2 * j]),
                Q(c["bounds"][2 * j + 1]),
                10**30,
            )


def verify(doc):
    for (k, name, lo, hi, scale), r in zip(targets(), doc, strict=True):
        if (r["cut"], r["quantity"]) != (k, name) or r["height"] != height(
            lo, hi, scale, r["basis"]
        ):
            raise ValueError("algebraic exclusion failed")


if __name__ == "__main__":
    data = []
    for k, name, lo, hi, scale in targets():
        degree = 5
        last, _ = lattice(lo, hi, scale, degree)
        rows = [
            [int(i == j) for j in range(degree + 1)] + [v] for i, v in enumerate(last)
        ]
        t = reduced(rows)
        h = height(lo, hi, scale, t)
        print(k, name, h, flush=True)
        data.append(dict(cut=k, quantity=name, height=h, basis=t))
    (CERT / "algebraic.json").write_text(json.dumps(data, indent=2) + "\n")
