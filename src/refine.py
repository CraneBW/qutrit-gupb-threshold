"""High-precision discovery of rays followed by integer certification."""

import json
from fractions import Fraction as Q

import mpmath as mp

from src.canonical import cover, rayleigh
from src.contact import hessian
from src.model import CERT, P, blocks


def polish(r, digits):
    k = r["cut"]
    u, v = r["u"], r["v"]
    p = max(range(3), key=lambda i: abs(u[i]))
    q = max(range(9), key=lambda i: abs(v[i]))
    ii = [i for i in range(3) if i != p]
    jj = [i for i in range(9) if i != q]
    coeff = blocks(P, k)
    b = [[mp.matrix(coeff[i, j].tolist()) for j in range(3)] for i in range(3)]

    def unpack(z):
        u, v = mp.matrix([1] * 3), mp.matrix([1] * 9)
        for i, val in zip(ii, z[:2]):
            u[i] = val
        for j, val in zip(jj, z[2:]):
            v[j] = val
        return u, v

    def eq(*z):
        u, v = unpack(z)
        m = sum(
            (u[i] * u[j] * b[i][j] for i in range(3) for j in range(3)), mp.zeros(9)
        )
        n = mp.matrix([[(v.T * b[i][j] * v)[0] for j in range(3)] for i in range(3)])
        lam = (v.T * m * v)[0] / (mp.fdot(u, u) * mp.fdot(v, v))
        gu = n * u - lam * mp.fdot(v, v) * u
        gv = m * v - lam * mp.fdot(u, u) * v
        return tuple(gu[i] for i in ii) + tuple(gv[j] for j in jj)

    start = [mp.mpf(u[i]) / u[p] for i in ii] + [mp.mpf(v[i]) / v[q] for i in jj]
    root = mp.findroot(eq, tuple(start), tol=mp.mpf(10) ** (-digits - 12))
    uu, vv = unpack(list(root))
    return [[int(mp.nint(x * 10**digits)) for x in z] for z in (uu, vv)]


if __name__ == "__main__":
    mp.mp.dps = 85
    path = CERT / "canonical.json"
    if path.exists():
        previous = json.loads(path.read_text())
    else:
        from src.canonical_search import search

        previous = []
        for k in range(3):
            _, u, v = search(k)
            previous.append(
                dict(
                    cut=k,
                    u=[round(float(z) * 10**14) for z in u],
                    v=[round(float(z) * 10**14) for z in v],
                )
            )

    canon, contacts = [], []
    for k, r in enumerate(previous):
        u, v = polish(r, 58)
        val = rayleigh(k, u, v)
        denom = 10**52
        lower = Q(val.numerator * denom // val.denominator, denom)
        upper = lower + Q(1, denom)
        counts = cover(k, lower, max_depth=145)
        new = dict(cut=k, u=u, v=v, lower=str(lower), upper=str(upper), cover=counts)
        canon.append(new)
        pivot = max(range(3), key=lambda j: abs(u[j]))
        last = max(range(9), key=lambda j: abs(v[j]))
        mid = [Q(u[j], u[pivot]) for j in range(3) if j != pivot]
        rad = Q(1, 10**32)
        box = [pivot, mid[0] - rad, mid[0] + rad, mid[1] - rad, mid[1] + rad]
        # A level sufficiently close to the ray for the isolation width.
        sep = Q(val.numerator * 10**72 // val.denominator + 1, 10**72)
        c = cover(k, sep, box, max_depth=145)
        hs = hessian(k, box, (lower, upper), last)
        contacts.append(
            dict(
                cut=k,
                pivot=pivot,
                last=last,
                bounds=list(map(str, box[1:])),
                level=str(sep),
                hessian_lower=hs,
                cover=c,
            )
        )
        print(k, "leaves", counts, c, flush=True)
    (CERT / "canonical.json").write_text(json.dumps(canon, indent=2) + "\n")
    (CERT / "contacts.json").write_text(json.dumps(contacts, indent=2) + "\n")
