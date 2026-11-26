"""Two-copy symmetric-extension search and exact, complex-valid dual certificates.

For a cut, E repeats the unordered pair coordinate in C^3 tensor C^3.
No square roots occur in E. All transposes use computational indices.
"""

import argparse
import json
from itertools import combinations_with_replacement

import numpy as np

from src.model import CERT, DEN, P, crossing, cut_order

PAIRS = list(combinations_with_replacement(range(3), 2))
REP = np.array(
    [
        9 * PAIRS.index(tuple(sorted((i, j)))) + a
        for i in range(3)
        for j in range(3)
        for a in range(9)
    ]
)


def transpose_indices(n, shape, slot):
    return (
        np.arange(n * n)
        .reshape(shape + shape)
        .swapaxes(slot, len(shape) + slot)
        .reshape(n, n)
    )


TV = transpose_indices(54, (6, 9), 1)
T1 = transpose_indices(81, (3, 3, 9), 0)


def search(cuts, iterations, tol):
    import cvxpy as cp
    from scipy.sparse import csr_matrix

    mix = cp.Variable()
    constraints, grams, marginals = [], [], []
    for cut in cuts:
        x = cp.Variable((54, 54), symmetric=True)
        flat = cp.reshape(x, (54**2,), order="C")
        full = 54 * REP[:, None] + REP[None, :]
        lift_t1 = full.ravel()[T1]
        conditions = [
            x >> 0,
            cp.reshape(flat[TV.ravel()], (54, 54), order="C") >> 0,
            cp.reshape(flat[lift_t1.ravel()], (81, 81), order="C") >> 0,
        ]
        constraints.extend(conditions)
        grams.append(conditions)
        im = np.argsort(cut_order(cut))
        rows = np.tile(np.arange(729), 3)
        cols = np.concatenate(
            [
                full[27 * i : 27 * (i + 1), 27 * i : 27 * (i + 1)][
                    np.ix_(im, im)
                ].ravel()
                for i in range(3)
            ]
        )
        tr = csr_matrix((np.ones(rows.size), (rows, cols)), shape=(729, 54**2))
        marginals.append(cp.reshape(tr @ flat, (27, 27), order="C"))
    target = np.eye(27) - P.astype(float) / DEN
    eq = sum(marginals) == target + mix * np.eye(27)
    problem = cp.Problem(cp.Minimize(mix), [eq, *constraints])
    problem.solve(
        solver="SCS",
        eps=tol,
        max_iters=iterations,
        acceleration_lookback=10,
        verbose=False,
    )
    if mix.value is None or eq.dual_value is None:
        raise RuntimeError(problem.status)
    w = eq.dual_value
    dual = [[k.dual_value for k in row] for row in grams]
    print(
        "extension",
        cuts,
        problem.status,
        problem.solver_stats.num_iters,
        "s",
        mix.value,
        "t",
        27 * mix.value / (13 + 27 * mix.value),
        flush=True,
    )
    return w, dual


def compress(a):
    return [int(x) for x in a[np.triu_indices(len(a))]]


def expand(values, size):
    if len(values) != size * (size + 1) // 2 or any(type(v) is not int for v in values):
        raise ValueError("malformed upper triangle")
    a = np.zeros((size, size), dtype=object)
    i, j = np.triu_indices(size)
    a[i, j] = a[j, i] = np.array(values, dtype=object)
    return a


def lift(w, cut):
    ix = cut_order(cut)
    full = np.kron(np.eye(3, dtype=int), w[np.ix_(ix, ix)])
    return compress_lift(full)


def compress_lift(full):
    a = np.zeros((54, 54), dtype=full.dtype)
    np.add.at(a, (REP[:, None], REP[None, :]), full)
    return a


def gram0(w, cut, gv, g1):
    return lift(w, cut) - gv.ravel()[TV] - compress_lift(g1.ravel()[T1])


def rationalize(cuts, w, dual):
    # A small positive diagonal absorbs rounding, dual residuals and cone tolerances.
    from src.exact import positive_definite

    scale = 10**15

    def rounded(m):
        return np.rint((m + m.T) * (scale / 2)).astype(np.int64)

    witness = rounded(w)
    data = {}
    worst = 0
    for cut, (_, gv, g1) in zip(cuts, dual):
        gv, g1 = rounded(gv), rounded(g1)
        for gram in (gv, g1):
            bump = max(10, int(np.ceil(-np.linalg.eigvalsh(gram)[0])) + 10)
            gram[np.diag_indices(len(gram))] += bump
            assert positive_definite(gram.astype(object))
        g0 = gram0(witness, cut, gv, g1)
        worst = max(worst, int(np.ceil(-np.linalg.eigvalsh(g0)[0])) + 30)
        data[str(cut)] = {"gv": compress(gv), "g1": compress(g1)}
    witness += worst * np.eye(27, dtype=np.int64)
    doc = {
        "scheme": "complex-two-copy-v1",
        "w": compress(witness),
        "cuts": data,
        "threshold": str(crossing(witness.astype(object))),
    }
    verify(doc, cuts)
    return doc


def verify(doc, cuts):
    from src.exact import positive_definite

    if doc["scheme"] != "complex-two-copy-v1" or set(doc["cuts"]) != set(
        map(str, cuts)
    ):
        raise ValueError("wrong cone")
    w = expand(doc["w"], 27)
    for k in cuts:
        c = doc["cuts"][str(k)]
        gv, g1 = expand(c["gv"], 54), expand(c["g1"], 81)
        if not all(positive_definite(m) for m in (gv, g1, gram0(w, k, gv, g1))):
            raise ValueError("Gram certificate failed")
    value = crossing(w)
    if doc["threshold"] != str(value):
        raise ValueError("incorrect expectation")
    return value


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "cuts", help="012 for genuine entanglement, 0/1/2 for single cuts"
    )
    parser.add_argument("--iterations", type=int, default=4500)
    parser.add_argument("--tol", type=float, default=2e-6)
    args = parser.parse_args()
    cs = list(map(int, args.cuts))
    candidate = rationalize(cs, *search(cs, args.iterations, args.tol))
    path = CERT / ("witness_" + args.cuts + ".json")
    from fractions import Fraction

    if not path.exists() or Fraction(candidate["threshold"]) > Fraction(
        json.loads(path.read_text())["threshold"]
    ):
        path.write_text(json.dumps(candidate, separators=(",", ":")) + "\n")
    print("certified", float(Fraction(candidate["threshold"])), flush=True)
