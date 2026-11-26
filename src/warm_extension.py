"""Refine a four-copy SDP from independently certified feasible primal and dual points."""

import argparse
import gzip
import json
from fractions import Fraction as Q
from itertools import combinations_with_replacement

import numpy as np
import scs
from scipy import sparse

from src.extension import compress, expand
from src.model import CERT, DEN, P, cut_order, crossing
from src.third_extension import dual_remainder, orbit_maps, verify


def pairs(n):
    return np.triu_indices(n)


def factor(i, j):
    return np.where(i == j, 1.0, np.sqrt(2.0))


def svec(a):
    i, j = pairs(len(a))
    return a[i, j] * factor(i, j)


def smat(v, n):
    i, j = pairs(n)
    a = np.zeros((n, n))
    a[i, j] = a[j, i] = v / factor(i, j)
    return a


def linear_map(idx, n):
    """Map svec(X) to svec of the matrix assembled from the flat indices."""
    i, j = pairs(idx.shape[-1])
    f = idx[..., i, j].reshape(-1, len(i))
    a, b = divmod(f, n)
    lo, hi = np.minimum(a, b), np.maximum(a, b)
    col = lo * n - lo * (lo - 1) // 2 + hi - lo
    row = np.broadcast_to(np.arange(len(i)), f.shape)
    val = factor(i, j) / factor(a, b)
    return sparse.coo_matrix(
        (val.ravel(), (row.ravel(), col.ravel())), shape=(len(i), n * (n + 1) // 2)
    ).tocsc()


def primal_start(copies, n):
    doc = json.loads((CERT / "pure_012.json").read_text())
    rays = json.loads(gzip.decompress((CERT / "pure_rays_012.json.gz").read_bytes()))
    s = float(Q(doc["s"]))
    cov = [np.zeros((n, n)) for _ in range(3)]
    orbit = np.array(list(combinations_with_replacement(range(3), copies)))

    def normalized(raw, real_size):
        m = max(map(abs, raw))
        z = np.array([i / m for i in raw], dtype=float)
        if len(z) == 2 * real_size:
            z = z[:real_size] + 1j * z[real_size:]
        return z / np.linalg.norm(z)

    for cut, u, v, _, p in rays:
        x = normalized(u, 3)
        y = normalized(v, 9)
        z = np.kron(np.prod(x[orbit], axis=1), y)
        cov[cut] += float(Q(p)) * (13 + 27 * s) * np.outer(z, z.conj()).real
    return np.r_[s, *map(svec, cov)]


def rationalize(w, all_g, maps, ptr, copies):
    # A cut-fixed diagonal perturbation is measured in the exact L(I) metric.
    scale = 10**15

    def integer(m):
        return np.rint((m + m.T) * (scale / 2)).astype(np.int64)

    w = integer(w)
    grams = []
    d = dual_remainder(
        np.eye(27, dtype=np.int64),
        0,
        {n: np.zeros(tab.shape, dtype=np.int64) for n, tab in maps.items()},
        maps,
        ptr,
    )
    inv = 1 / np.sqrt(np.diag(d))
    shift = -np.inf
    for k, gs in enumerate(all_g):
        g = {n: integer(a) for n, a in gs.items()}
        for m in g.values():
            bump = int(np.ceil(-np.linalg.eigvalsh(m)[0])) + 64
            m[np.diag_indices(len(m))] += bump
        r = dual_remainder(w, k, g, maps, ptr)
        shift = max(shift, -np.linalg.eigvalsh(inv[:, None] * r * inv[None, :])[0])
        grams.append(g)
    w[np.diag_indices(27)] += int(np.ceil(shift)) + 64
    out = {
        "scheme": {3: "complex-three-copy-v1", 4: "complex-four-copy-v1"}[copies],
        "w": compress(w),
        "cuts": {
            str(k): {n: compress(v) for n, v in g.items()} for k, g in enumerate(grams)
        },
        "threshold": str(crossing(w.astype(object))),
    }
    verify(out, [0, 1, 2])
    return out


def search(copies, rounds, iterations, eps):
    maps, ptr = orbit_maps(copies)
    n = len(maps["v"])
    dim = n * (n + 1) // 2
    path = CERT / f"witness{copies}_012.json"
    old = json.loads(path.read_text())
    x = primal_start(copies, n)
    w = expand(old["w"], 27).astype(float)
    trace = w.trace()
    y = [svec(w / trace)]
    constraints = [
        sparse.eye(dim, format="csc"),
        *(linear_map(tab, n) for tab in maps.values()),
    ]
    cut_cone = sparse.vstack(constraints, format="csc")
    eq = [sparse.csc_matrix(-svec(np.eye(27))[:, None])]
    cone_sizes = []
    for k in range(3):
        ix = np.argsort(cut_order(k))
        eq.append(linear_map(ptr[:, ix][:, :, ix], n))
        g = {
            name: expand(old["cuts"][str(k)][name], len(tab)).astype(float)
            for name, tab in maps.items()
        }
        rem = dual_remainder(w, k, g, maps, ptr)
        for m in [rem, *g.values()]:
            y.append(svec(m / trace))
            cone_sizes.append(len(m))
    eq = sparse.hstack(eq, format="csc")
    psd = sparse.block_diag([cut_cone] * 3, format="csc")
    A = sparse.vstack(
        [eq, sparse.hstack([sparse.csc_matrix((psd.shape[0], 1)), -psd])], format="csc"
    )
    b = np.r_[svec(np.eye(27) - P.astype(float) / DEN), np.zeros(psd.shape[0])]
    c = np.zeros(A.shape[1])
    c[0] = 1
    y = np.concatenate(y)
    sl = b - A @ x
    print(
        "warm",
        copies,
        "primal, dual residual",
        max(abs(sl[:378])),
        max(abs(A.T @ y + c)),
        flush=True,
    )
    solver = scs.SCS(
        {"A": A, "b": b, "c": c},
        {"z": 378, "s": cone_sizes},
        eps_abs=eps,
        eps_rel=eps,
        max_iters=iterations,
        verbose=False,
    )
    for i in range(rounds):
        sol = solver.solve(x=x, y=y, s=sl) if i == 0 else solver.solve()
        y = sol["y"]
        w = smat(y[:378], 27)
        offset = 378
        all_g = []
        for k in range(3):
            offset += dim
            g = {}
            for name, tab in maps.items():
                size = len(tab)
                length = size * (size + 1) // 2
                g[name] = smat(y[offset : offset + length], size)
                offset += length
            all_g.append(g)
        doc = rationalize(w, all_g, maps, ptr, copies)
        t = Q(doc["threshold"])
        if t > Q(old["threshold"]):
            old = doc
            path.write_text(json.dumps(doc, separators=(",", ":")) + "\n")
        print(
            "refinement",
            i + 1,
            sol["info"]["status"],
            sol["info"]["iter"],
            float(t),
            flush=True,
        )
        if sol["info"]["status_val"] == 1:
            break


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--copies", type=int, choices=[3, 4], default=4)
    p.add_argument("--rounds", type=int, default=3)
    p.add_argument("--iterations", type=int, default=1400)
    p.add_argument("--eps", type=float, default=2e-10)
    args = p.parse_args()
    search(args.copies, args.rounds, args.iterations, args.eps)
