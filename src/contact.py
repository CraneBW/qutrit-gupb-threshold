"""Certified contact isolation. Directed dyadic intervals and second-order Taylor jets."""

import json
from fractions import Fraction as Q


from src.canonical import cover, rayleigh
from src.model import CERT, DEN, P, blocks

S = 1 << 140


class Interval:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        if lo > hi:
            raise ValueError("empty interval")
        self.lo, self.hi = lo, hi

    @classmethod
    def bounds(cls, a, b):
        a, b = Q(a) * S, Q(b) * S
        return cls(a.numerator // a.denominator, -((-b.numerator) // b.denominator))

    def __add__(a, b):
        return Interval(a.lo + b.lo, a.hi + b.hi)

    def __neg__(a):
        return Interval(-a.hi, -a.lo)

    def __sub__(a, b):
        return a + (-b)

    def __mul__(a, b):
        vals = (a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi)
        return Interval(min(vals) // S, -((-max(vals)) // S))

    def inv(a):
        if a.lo <= 0 <= a.hi:
            raise ValueError("interval pivot contains zero")
        return Interval(S * S // a.hi, -((-S * S) // a.lo))


ZERO, ONE = (Interval.bounds(q, q) for q in (0, 1))
COEFFS = [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)]
CONV = [
    [
        (i, j)
        for i, a in enumerate(COEFFS)
        for j, b in enumerate(COEFFS)
        if (a[0] + b[0], a[1] + b[1]) == degree
    ]
    for degree in COEFFS
]


class Jet:
    """Coefficients of the truncated Taylor expansion about an arbitrary box point."""

    def __init__(self, coeff):
        self.c = coeff

    @classmethod
    def const(cls, i):
        return cls([i, ZERO, ZERO, ZERO, ZERO, ZERO])

    def __add__(a, b):
        return Jet([x + y for x, y in zip(a.c, b.c)])

    def __sub__(a, b):
        return Jet([x - y for x, y in zip(a.c, b.c)])

    def __mul__(a, b):
        return Jet([sum((a.c[i] * b.c[j] for i, j in pairs), ZERO) for pairs in CONV])

    def inv(a):
        v = a.c[0].inv()
        coeff = [v]
        for pairs in CONV[1:]:
            coeff.append(
                -v * sum((a.c[i] * coeff[j] for i, j in pairs if i != 0), ZERO)
            )
        return Jet(coeff)


def hessian(cut, box, eps, last):
    pivot, *q = box
    x = [Jet.const(Interval.bounds(q[0], q[1])), Jet.const(Interval.bounds(q[2], q[3]))]
    x[0].c[1] = x[1].c[2] = ONE
    x.insert(pivot, Jet.const(ONE))
    b = blocks(P, cut)
    weight = Jet.const(Interval.bounds(eps[0] * DEN, eps[1] * DEN))
    sq = [x[i] * x[j] for i in range(3) for j in range(i, 3)]
    norm = sq[0] + sq[3] + sq[5]
    order = [i for i in range(9) if i != last] + [last]
    m = {}
    for h, i in enumerate(order):
        for k in range(h, 9):
            j = order[k]
            co = [
                int(b[a, c, i, j]) * (1 if a == c else 2)
                for a in range(3)
                for c in range(a, 3)
            ]
            z = Jet.const(ZERO)
            for n, f in zip(co, sq):
                if n:
                    z = z + Jet(
                        [
                            Interval(v.lo * n, v.hi * n)
                            if n >= 0
                            else Interval(v.hi * n, v.lo * n)
                            for v in f.c
                        ]
                    )
            m[h, k] = z - norm * weight if i == j else z
    for i in range(8):
        if m[i, i].c[0].lo <= 0:
            raise ValueError("simplicity minor not certified positive")
        v = m[i, i].inv()
        for j in range(i + 1, 9):
            f = m[i, j] * v
            for k in range(j, 9):
                m[j, k] = m[j, k] - f * m[i, k]
    a, b, c = m[8, 8].c[3:]
    two = Interval.bounds(2, 2)
    aa, cc = a * two, c * two
    det = aa * cc - b * b
    if min(aa.lo, det.lo) <= 0:
        raise ValueError("strict convexity failed")
    return [str(Q(aa.lo, S)), str(Q(det.lo, S))]


def verify(doc, canonical):
    k = doc["cut"]
    box = [doc["pivot"], *map(Q, doc["bounds"])]
    r = canonical[k]
    eps = [Q(r["lower"]), Q(r["upper"])]
    level = rayleigh(k, r["u"], r["v"])
    upper = Q(doc.get("level", level))
    if (
        upper < level
        or cover(k, upper, box) != doc["cover"]
        or hessian(k, box, eps, doc["last"]) != doc["hessian_lower"]
    ):
        raise ValueError("contact isolation failed")


if __name__ == "__main__":
    data = json.loads((CERT / "canonical.json").read_text())
    for record in json.loads((CERT / "contacts.json").read_text()):
        verify(record, data)
        print("isolated", "ABC"[record["cut"]])
