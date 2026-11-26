"""Continuous Gauss–Newton polishing of an existing primal certificate.

Only the rational matrix identities in pure_certificate.py are used as evidence.
"""

import argparse
import json
from fractions import Fraction as Q

import numpy as np
from scipy.linalg import solve

from src.extension import expand
from src.model import CERT, DEN, P, cut_order
from src.pure_certificate import certify, save


class Atoms:
    """Rows hold pure rays. The second factor absorbs each amplitude."""

    def __init__(self, cut, u, v):
        self.cut = cut
        self.u = np.array(u)
        self.v = np.array(v)
        self.complex = np.iscomplexobj(self.u)
        self.inv = np.argsort(cut_order(cut))
        self.count = len(u)
        self.size = self.count * 12 * (2 if self.complex else 1)

    def try_step(self, d):
        if self.complex:
            a, b = np.split(d, 2)
            d = a + 1j * b
        d = d.reshape(self.count, 12)
        return Atoms(self.cut, self.u + d[:, :3], self.v + d[:, 3:])

    def matrix(self, jacobian):
        u, v = self.u, self.v
        z = (u[:, :, None] * v[:, None, :]).reshape(-1, 27)[:, self.inv]
        total = (z.T @ z.conj()).real
        if not jacobian:
            return total, None
        i, j = np.triu_indices(27)
        # For all 12 factor coordinates, build the derivative of u tensor v.
        du = np.eye(3)[None, :, :, None] * v[:, None, None, :]
        dv = u[:, None, :, None] * np.eye(9)[None, :, None, :]
        dz = np.concatenate([du, dv], axis=1).reshape(self.count, 12, 27)[
            :, :, self.inv
        ]
        lhs = dz[:, :, i] * z[:, None, j].conj()
        rhs = dz[:, :, j] * z[:, None, i].conj()
        real = (lhs.real + rhs.real).reshape(-1, len(i))
        if self.complex:
            real = np.vstack([real, (-lhs.imag - rhs.imag).reshape(-1, len(i))])
        return total, real.T


def load_blocks(doc, discard):
    groups = {}
    for k, u, entries in doc["blocks"]:
        x = np.array(u, dtype=float)
        g = expand(entries, 3 * len(u)).astype(float) * (x @ x) / doc["scale"]
        if len(u) == 6:
            x = x[:3] + 1j * x[3:]
            g = g[:9, :9] + g[9:, 9:] + 1j * (g[9:, :9] - g[:9, 9:])
        x /= np.linalg.norm(x)
        e, v = np.linalg.eigh(g)
        xs, vs = groups.setdefault((k, len(u)), ([], []))
        for j in np.flatnonzero(e > discard):
            xs.append(x.copy())
            vs.append(v[:, j] * np.sqrt(e[j]))
    return [Atoms(k, u, v) for (k, _), (u, v) in groups.items() if u]


def load_atoms(doc):
    groups = {}
    amp = np.sqrt(doc["coefficient"] / doc["scale"])
    for k, u, v in doc["atoms"]:
        x = np.array(u, dtype=float)
        y = np.array(v, dtype=float)
        if len(u) == 6:
            x = x[:3] + 1j * x[3:]
            y = y[:9] + 1j * y[9:]
        norm = np.linalg.norm(x)
        xs, ys = groups.setdefault((k, len(u)), ([], []))
        xs.append(x / norm)
        ys.append(y * (amp * norm))
    return [Atoms(k, u, v) for (k, _), (u, v) in groups.items()]


def least_squares(groups, s, iters):
    i, j = np.triu_indices(27)
    fac = np.where(i == j, 1, np.sqrt(2.0))
    target = np.eye(27) * (1 + s) - P.astype(float) / DEN
    damping = 1e-6
    current = groups
    for _ in range(iters):
        parts = [g.matrix(True) for g in current]
        res = fac * (sum(m for m, _ in parts) - target)[i, j]
        norm = np.linalg.norm(res)
        if norm < 2e-13:
            break
        jmat = np.concatenate([d for _, d in parts], axis=1) * fac[:, None]
        normal = jmat @ jmat.T
        good = False
        for attempt in range(12):
            mat = normal.copy()
            mat[np.diag_indices(len(mat))] += damping
            mult = solve(mat, res, assume_a="pos")
            dirs = -jmat.T @ mult
            segs = np.split(dirs, np.cumsum([g.size for g in current])[:-1])
            nxt = [g.try_step(d) for g, d in zip(current, segs)]
            r = fac * (sum(g.matrix(False)[0] for g in nxt) - target)[i, j]
            if np.linalg.norm(r) < norm:
                current = nxt
                damping = max(1e-13, damping * 0.4)
                good = True
                break
            damping *= 5
        if not good:
            break
    err = np.linalg.norm(sum(g.matrix(False)[0] for g in current) - target)
    return current, err


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cuts")
    p.add_argument("--rounds", type=int, default=7)
    p.add_argument("--iters", type=int, default=45)
    p.add_argument("--discard", type=float, default=0.0002)
    p.add_argument("--resume", action="store_true")
    args = p.parse_args()
    cs = list(map(int, args.cuts))
    name = args.cuts + ("_complex" if len(cs) == 3 else "")
    baseline = json.loads((CERT / f"decomposition_{name}.json").read_text())
    witness_file = "witness3_" if len(cs) == 3 else "witness_"
    t = Q(
        json.loads((CERT / f"{witness_file}{args.cuts}.json").read_text())["threshold"]
    )
    low = float(13 * t / (27 * (1 - t)))
    high = float(Q(baseline["s"]))
    groups = load_blocks(baseline, args.discard)
    if args.resume:
        pure = json.loads((CERT / f"pure_{args.cuts}.json").read_text())
        groups = load_atoms(pure)
        high = min(high, float(Q(pure["s"])))
    print(name, "initial rays", sum(g.count for g in groups), flush=True)
    for it in range(args.rounds):
        s = (low + high) / 2
        result, res = least_squares(groups, s, args.iters)
        doc = certify(cs, s, result)
        save(doc)
        st = float(Q(doc["s"]))
        print(
            name,
            it,
            "s",
            s,
            "residual",
            res,
            "cert s",
            st,
            "t",
            float(Q(doc["threshold"])),
            flush=True,
        )
        if res < 2e-9:
            high = min(high, st)
            groups = result
        else:
            # Numerical exploration only. This update does not certify a lower bound.
            low = s
            if it == 0:
                groups = result
