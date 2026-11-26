"""Floating-point discovery only. Exact bounds are replayed by canonical.py."""

import numpy as np
from scipy.optimize import minimize
from src.model import P, DEN, blocks


def search(cut):
    b = blocks(P.astype(float) / DEN, cut)

    def f(x):
        n = x @ x
        e, v = np.linalg.eigh(np.einsum("i,j,ijkl->kl", x, x, b) / n)
        g = np.einsum("j,k,l,ijkl->i", x, v[:, 0], v[:, 0], b)
        return e[0], (2 / n) * (g - e[0] * x)

    rng = np.random.default_rng(12785)
    results = []
    for x in rng.normal(size=(180, 3)):
        opt = minimize(
            f, x / np.linalg.norm(x), jac=True, method="BFGS", options={"gtol": 1e-13}
        )
        u = opt.x / opt.x[np.argmax(np.abs(opt.x))]
        results.append((opt.fun, u))
    e, u = min(results, key=lambda z: z[0])
    m = np.einsum("i,j,ijkl->kl", u, u, b)
    v = np.linalg.eigh(m)[1][:, 0]
    return e, u, v / v[np.argmax(np.abs(v))]


if __name__ == "__main__":
    for k in range(3):
        e, u, v = search(k)
        print(
            k,
            format(e, ".16g"),
            np.round(u * 10**11).astype(int).tolist(),
            np.round(v * 10**11).astype(int).tolist(),
            flush=True,
        )
