"""Third and fourth symmetric powers across each cut. Exact integer adjoints use orbit indices."""

import argparse
import json
from fractions import Fraction
from itertools import product, combinations_with_replacement

import numpy as np

from src.exact import positive_definite
from src.extension import compress, expand
from src.model import CERT, DEN, P, crossing, cut_order


def orbit_maps(copies=3):
    from math import comb

    orbits = list(combinations_with_replacement(range(3), copies))
    numbers = {t: i for i, t in enumerate(orbits)}
    size = 9 * comb(copies + 2, 2)

    def index(t, a):
        return 9 * numbers[tuple(sorted(t))] + a

    maps = [("v", 0, True), ("x", 1, False), ("xv", 1, True)]
    if copies == 4:
        maps.append(("xx", 2, False))
    mats = {}
    for name, first, tv in maps:
        left = combinations_with_replacement(range(3), first)
        right = combinations_with_replacement(range(3), copies - first)
        labels = [(*x, *y, a) for x, y, a in product(left, right, range(9))]
        slots = list(range(first)) + ([copies] if tv else [])
        tab = np.empty((len(labels), len(labels)), dtype=int)
        for i, row in enumerate(labels):
            for j, col in enumerate(labels):
                r = list(row)
                c = list(col)
                for s in slots:
                    r[s], c[s] = c[s], r[s]
                tab[i, j] = size * index(r[:-1], r[-1]) + index(c[:-1], c[-1])
        mats[name] = tab
    ptr = np.array(
        [
            [
                [
                    size * index((*pre, k // 9), k % 9)
                    + index((*pre, col // 9), col % 9)
                    for col in range(27)
                ]
                for k in range(27)
            ]
            for pre in product(range(3), repeat=copies - 1)
        ]
    )
    return mats, ptr


def dual_remainder(w, cut, grams, maps, ptr):
    ix = cut_order(cut)
    size = len(maps["v"])
    lifted = np.zeros(size * size, dtype=w.dtype)
    for ind in ptr:
        np.add.at(lifted, ind, w[np.ix_(ix, ix)])
    for name, tab in maps.items():
        np.add.at(lifted, tab, -grams[name])
    return lifted.reshape(size, size)


def verify(doc, cuts):
    copies = {"complex-three-copy-v1": 3, "complex-four-copy-v1": 4}[doc["scheme"]]
    if set(doc["cuts"]) != set(map(str, cuts)):
        raise ValueError("wrong cone")
    maps, ptr = orbit_maps(copies)
    w = expand(doc["w"], 27)
    for k in cuts:
        g = {n: expand(doc["cuts"][str(k)][n], len(ind)) for n, ind in maps.items()}
        if not all(
            positive_definite(m)
            for m in (*g.values(), dual_remainder(w, k, g, maps, ptr))
        ):
            raise ValueError("third extension certificate failed")
    t = crossing(w)
    if str(t) != doc["threshold"]:
        raise ValueError("wrong expectation")
    return t


def search(cuts, eps, limit, copies=3):
    import cvxpy as cp
    from scipy.sparse import csr_matrix

    matrices, ptr = orbit_maps(copies)
    size = len(matrices["v"])
    s = cp.Variable()
    marg = []
    cons = []
    dual = {}
    for k in cuts:
        x = cp.Variable((size, size), symmetric=True)
        z = cp.reshape(x, (size * size,), order="C")
        cons.append(x >> 0)
        dual[k] = {}
        for n, idx in matrices.items():
            con = cp.reshape(z[idx.ravel()], idx.shape, order="C") >> 0
            dual[k][n] = con
            cons.append(con)
        order = np.argsort(cut_order(k))
        cols = ptr[:, order][:, :, order].ravel()
        rows = np.tile(np.arange(729), len(ptr))
        tr = csr_matrix((np.ones(len(cols)), (rows, cols)), shape=(729, size * size))
        marg.append(cp.reshape(tr @ z, (27, 27), order="C"))
    eq = sum(marg) == np.eye(27) - P.astype(float) / DEN + s * np.eye(27)
    prob = cp.Problem(cp.Minimize(s), [eq, *cons])
    prob.solve(solver="SCS", eps=eps, max_iters=limit, verbose=False)
    print(prob.status, prob.solver_stats.num_iters, "s", s.value, flush=True)

    def integer(m):
        return np.rint((m + m.T) * 5e13).astype(np.int64)

    w = integer(eq.dual_value)
    worst = 0
    data = {}
    for k, gs in dual.items():
        g = {n: integer(con.dual_value) for n, con in gs.items()}
        for v in g.values():
            v[np.diag_indices(len(v))] += max(
                100, 100 - int(np.floor(np.linalg.eigvalsh(v)[0]))
            )
        z = dual_remainder(w, k, g, matrices, ptr)
        worst = max(worst, 100 - int(np.floor(np.linalg.eigvalsh(z)[0])))
        data[str(k)] = {n: compress(v) for n, v in g.items()}
    w[np.diag_indices(27)] += worst
    doc = dict(
        scheme={3: "complex-three-copy-v1", 4: "complex-four-copy-v1"}[copies],
        cuts=data,
        w=compress(w),
        threshold=str(crossing(w.astype(object))),
    )
    t = verify(doc, cuts)
    print("certified", float(t), flush=True)
    dest = CERT / (f"witness{copies}_" + "".join(map(str, cuts)) + ".json")
    if not dest.exists() or Fraction(json.loads(dest.read_text())["threshold"]) < t:
        dest.write_text(json.dumps(doc, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--eps", type=float, default=2e-7)
    p.add_argument("--limit", type=int, default=12000)
    p.add_argument("--copies", type=int, choices=[3, 4], default=3)
    a = p.parse_args()
    search([0, 1, 2], a.eps, a.limit, a.copies)
