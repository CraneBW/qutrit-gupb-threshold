"""Cutting-plane reweighting of the fourteen projector coefficients with fixed Grams."""

import argparse
import json
from fractions import Fraction as Q

import numpy as np
from scipy.linalg import eigh
from scipy.optimize import linprog

from src.extension import compress, expand
from src.model import CERT, NORMS, VECTORS, crossing
from src.third_extension import dual_remainder, orbit_maps, verify


def improve(doc, copies, target, rounds):
    maps, ptr = orbit_maps(copies)
    sizes = {name: len(m) for name, m in maps.items()}
    zeros = {name: np.zeros((n, n)) for name, n in sizes.items()}
    w = expand(doc["w"], 27)
    scale = float(w.trace())
    amp = 1e-6
    basis = [np.outer(v, v) for v in VECTORS]
    trial = np.zeros(14)
    oldopt = -np.inf
    best = trial.copy()
    planes = []
    rhs = []
    arms = []
    eye = np.eye(27)
    weight = np.full(14, float(target) / 27)
    for k in range(3):
        g = {
            n: expand(doc["cuts"][str(k)][n], sz).astype(float)
            for n, sz in sizes.items()
        }
        dd = dual_remainder(eye, k, zeros, maps, ptr).diagonal()
        d = 1 / np.sqrt(dd)

        def norm(z):
            return d[:, None] * z * d[None, :]

        base = norm(dual_remainder(w.astype(float), k, g, maps, ptr)) / (scale * amp)
        dirs = np.array(
            [
                norm(dual_remainder(b.astype(float) / n, k, zeros, maps, ptr))
                for b, n in zip(basis, NORMS)
            ]
        )
        arms.append((base, dirs))
    for _ in range(rounds):
        values = []
        for base, dirs in arms:
            matrix = base + np.tensordot(trial, dirs, axes=1)
            eig, v = eigh(matrix, subset_by_index=[0, 2])
            values.append(eig[0])
            for j, val in enumerate(eig):
                grad = (dirs @ v[:, j]) @ v[:, j]
                # Always use Rayleigh quotients for the value and affine intercept.
                planes.append(np.r_[-grad, 1.0])
                rhs.append(float(v[:, j] @ base @ v[:, j]))
        value = min(values) - weight @ trial
        if value > oldopt:
            best, oldopt = trial.copy(), value
        sol = linprog(
            np.r_[weight, -1],
            A_ub=planes,
            b_ub=rhs,
            bounds=[(-150, 150)] * 14 + [(None, None)],
            method="highs",
        )
        if not sol.success:
            break
        if -sol.fun - oldopt < 1e-6:
            break
        trial = sol.x[:14]
    for b, n, x in zip(basis, NORMS, best):
        w += int(round(x * amp * scale / n)) * b
    upper = []
    for k in range(3):
        g = {
            n: expand(doc["cuts"][str(k)][n], sz).astype(float)
            for n, sz in sizes.items()
        }
        d = 1 / np.sqrt(dual_remainder(eye, k, zeros, maps, ptr).diagonal())
        m = d[:, None] * dual_remainder(w.astype(float), k, g, maps, ptr) * d[None, :]
        upper.append(eigh(m, eigvals_only=True, subset_by_index=[0, 0])[0])
    w[np.diag_indices(27)] -= int(np.floor(min(upper))) - 64
    candidate = {**doc, "w": compress(w), "threshold": str(crossing(w))}
    t = verify(candidate, [0, 1, 2])
    print("fixed-Gram optimization", copies, float(t), flush=True)
    return candidate


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--copies", choices=[3, 4], default=4, type=int)
    p.add_argument("--rounds", default=220, type=int)
    p.add_argument("--output")
    a = p.parse_args()
    path = CERT / f"witness{a.copies}_012.json"
    old = json.loads(path.read_text())
    target = Q(json.loads((CERT / "pure_012.json").read_text())["threshold"])
    out = improve(old, a.copies, target, a.rounds)
    if Q(out["threshold"]) > Q(old["threshold"]):
        from pathlib import Path

        (Path(a.output) if a.output else path).write_text(
            json.dumps(out, separators=(",", ":")) + "\n"
        )
