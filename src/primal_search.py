"""Discover rational primal atoms using finite direction SDPs and adaptive pricing."""

import argparse
from fractions import Fraction
from itertools import product
from math import gcd
from functools import reduce

import clarabel
import numpy as np
from scipy import sparse
from scipy.optimize import minimize

from src.model import DEN, P, TABLE, blocks, cut_order
from src.decomposition import rationalize, save


def primitive(x):
    x = np.array(x, dtype=int)
    j = np.argmax(abs(x))
    if x[j] == 0:
        raise ValueError("zero vector")
    return tuple(map(int, x // (int(np.sign(x[j])) * reduce(gcd, x))))


def initial(k):
    rays = {primitive(x) for x in product((-1, 0, 1), repeat=3) if any(x)}
    local = [r[k] for r in TABLE]
    for i, x in enumerate(local):
        rays.add(primitive(x))
        for y in local[:i]:
            z = np.cross(x, y)
            if np.any(z):
                rays.add(primitive(z))
    return sorted(rays)


def finite(pools, cuts):
    upper = np.triu_indices(27)
    if len(cuts) == 1:
        ix = cut_order(cuts[0])
        pairs = [
            (ix[9 * i + a], ix[9 * j + b])
            for j in range(3)
            for i in range(j + 1)
            for b in range(9)
            for a in range(b + 1)
        ]
        upper = tuple(np.array(pairs).T)
    target = (np.eye(27) - P.astype(float) / DEN)[upper]
    unit = np.eye(27)[upper]
    dim = len(target)
    cone = [clarabel.ZeroConeT(1)]
    constraints = [sparse.csc_matrix(unit[None, :])]
    candidates = []
    for cut in cuts:
        ix = np.argsort(cut_order(cut))
        i, a = divmod(ix[upper[0]], 9)
        j, b = divmod(ix[upper[1]], 9)
        for u in pools[cut]:
            x = np.asarray(u, dtype=float)
            x /= np.linalg.norm(x)
            n = len(x) * 3

            def piece(a1, b1, weight):
                hi, lo = np.maximum(a1, b1), np.minimum(a1, b1)
                factor = np.where(hi == lo, 1, 2**-0.5)
                return sparse.csc_matrix(
                    (-factor * weight, (hi * (hi + 1) // 2 + lo, np.arange(dim))),
                    shape=(n * (n + 1) // 2, dim),
                )

            if n == 9:
                matrix = piece(a, b, x[i] * x[j])
            else:
                re, im = x[:3], x[3:]
                r = re[i] * re[j] + im[i] * im[j]
                s = im[i] * re[j] - re[i] * im[j]
                matrix = (
                    piece(a, b, r)
                    + piece(a + 9, b + 9, r)
                    + piece(a, b + 9, s)
                    + piece(a + 9, b, -s)
                )
            matrix.eliminate_zeros()
            constraints.append(matrix)
            cone.append(clarabel.PSDTriangleConeT(n))
            candidates.append((cut, u))
    mat = sparse.vstack(constraints, format="csc")
    rhs = np.zeros(mat.shape[0])
    rhs[0] = 1
    options = clarabel.DefaultSettings()
    options.verbose = False
    options.max_threads = 2
    options.tol_gap_abs = options.tol_feas = options.tol_gap_rel = 5e-8
    for reg in (1e-8, 1e-7, 1e-6):
        options.static_regularization_constant = reg
        model = clarabel.DefaultSolver(
            sparse.csc_matrix((dim, dim)), target, mat, rhs, cone, options
        )
        sol = model.solve()
        if str(sol.status) in ("Solved", "AlmostSolved"):
            break
    if sol.x is None or not np.isfinite(sol.obj_val):
        raise RuntimeError(str(sol.status))
    w = np.zeros((27, 27))
    for i, j, v in zip(*upper, sol.x):
        w[i, j] += v / 2
        w[j, i] += v / 2
    out = []
    offset = 1
    for cut, u in candidates:
        n = 3 * len(u)
        z = sol.z[offset : offset + n * (n + 1) // 2]
        offset += len(z)
        b = np.zeros((n, n))
        for j in range(n):
            for i in range(j + 1):
                b[i, j] = b[j, i] = z[j * (j + 1) // 2 + i] * (1 if i == j else 2**-0.5)
        out.append((cut, u, b))
    return -sol.obj_val, w, out


def pricing(w, k, pool, complex_rays=False):
    b = blocks(w, k)
    n = 6 if complex_rays else 3

    def f(z):
        x = z[:3] + 1j * z[3:] if complex_rays else z
        norm = z @ z
        m = np.einsum("i,j,ijkl->kl", x.conj(), x, b) / norm
        e, v = np.linalg.eigh(m)
        g = np.einsum("j,k,l,ijkl->i", x, v[:, 0].conj(), v[:, 0], b)
        grad = 2 * (g - e[0] * x) / norm
        return e[0], np.r_[grad.real, grad.imag] if complex_rays else grad

    rng = np.random.default_rng(12785)
    panel = [np.asarray(v, dtype=float) for v in pool if len(v) == n]
    starts = list(rng.normal(size=(100, n))) + panel

    def normalized(x):
        x = x / np.linalg.norm(x)
        if not complex_rays:
            return x
        y = x[:3] + 1j * x[3:]
        return y * np.exp(-1j * np.angle(y[np.argmax(abs(y))]))

    seen = [normalized(v) for v in panel]
    result = []
    for v in starts:
        opt = minimize(
            f, v, jac=True, method="BFGS", options={"gtol": 1e-10, "maxiter": 90}
        )
        u = normalized(opt.x)
        if complex_rays and np.linalg.norm(u.imag) < 1e-5:
            continue
        if opt.fun < -2e-10 and all(
            max(abs(np.vdot(a, u)), abs(np.dot(a, u))) < 1 - 1e-12 for a in seen
        ):
            seen.append(u)
            r = np.r_[u.real, u.imag] if complex_rays else u
            result.append((opt.fun, primitive(np.rint(r * 1000000).astype(int))))
    return [v for _, v in sorted(result)]


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cuts")
    p.add_argument("--rounds", type=int, default=5)
    p.add_argument("--complex", action="store_true")
    p.add_argument("--resume", action="store_true")
    args = p.parse_args()
    cs = list(map(int, args.cuts))
    pools = {k: initial(k) for k in cs}
    suffix = "_complex" if args.complex else ""
    if args.resume:
        import json
        from src.model import CERT

        path = CERT / f"decomposition_{args.cuts}{suffix}.json"
        if not path.exists():
            path = CERT / f"decomposition_{args.cuts}.json"
        previous = json.loads(path.read_text())
        for k in cs:
            pools[k] = sorted(
                set(pools[k]) | {tuple(u) for c, u, _ in previous["blocks"] if c == k}
            )
    for it in range(args.rounds):
        s, w, out = finite(pools, cs)
        doc = rationalize(cs, s, out)
        print(
            args.cuts,
            it,
            "s",
            s,
            "certified upper",
            float(Fraction(doc["threshold"])),
            "blocks",
            len(doc["blocks"]),
            flush=True,
        )
        save(doc, suffix)
        if it + 1 < args.rounds:
            previous_pools = pools.copy()
            for k in cs:
                add = pricing(w, k, pools[k])
                if args.complex:
                    add += pricing(w, k, pools[k], True)
                active = [u for c, u, b in out if c == k and b.trace() > 3e-6]
                pools[k] = sorted(set(initial(k) + active + add))
            if pools == previous_pools:
                break
