"""Exact rationalized rank-one atoms plus an exact real product-frame correction."""

import gzip
import json
from fractions import Fraction as Q

import numpy as np

from src.decomposition import add_reserve, ambient, integer_rays
from src.extension import expand
from src.model import CERT, DEN, IDENTITY, P, cut_order


def pair_vectors(u, v, cut):
    order = np.argsort(cut_order(cut))
    u, v = np.asarray(u, dtype=object), np.asarray(v, dtype=object)
    if len(u) == 3:
        return np.kron(u, v)[order], np.zeros(27, dtype=object)
    a = np.kron(u[:3], v[:9]) - np.kron(u[3:], v[9:])
    b = np.kron(u[:3], v[9:]) + np.kron(u[3:], v[:9])
    return a[order], b[order]


def certify(cuts, s0, groups):
    n = 10**15
    scale = DEN * n**4
    s0 = Q(str(s0))
    s_num = round(s0 * scale)
    residual = (scale // DEN) * (DEN * IDENTITY - P) + s_num * IDENTITY
    atoms = []

    def rounded(x):
        z = np.r_[x.real, x.imag] if np.iscomplexobj(x) else x
        return [int(round(y * n)) for y in z]

    for g in groups:
        for x, y in zip(g.u, g.v):
            norm = np.linalg.norm(x)
            u, v = rounded(x / norm), rounded(y * norm)
            a, b = pair_vectors(u, v, g.cut)
            residual -= DEN * (np.outer(a, a) + np.outer(b, b))
            atoms.append([g.cut, u, v])
    reserve = []
    extra = add_reserve(reserve, cuts, residual)
    s = Q(6 * s_num + extra, 6 * scale)
    doc = {
        "scheme": "pure-plus-frame-v1",
        "cuts": cuts,
        "scale": 6 * scale,
        "coefficient": 6 * DEN,
        "s": str(s),
        "threshold": str(27 * s / (13 + 27 * s)),
        "atoms": atoms,
        "reserve": reserve,
    }
    doc["ray_count"] = sum(1 if len(u) == 3 else 2 for _, u, _ in atoms) + 9 * len(
        reserve
    )
    verify(doc, cuts)
    return doc


def explicit_ray(cut, u, v, coefficient):
    probability = coefficient * sum(x * x for x in u) * sum(x * x for x in v)
    return [cut, u, v, str(coefficient), str(probability)]


def rays(doc):
    trace = 13 + 27 * Q(doc["s"])
    unit = Q(1, doc["scale"]) / trace
    for cut, u, v in doc["atoms"]:
        w = unit * doc["coefficient"]
        if len(u) == 3:
            yield explicit_ray(cut, u, v, w)
        else:
            yield explicit_ray(cut, u, v, w / 2)
            yield explicit_ray(
                cut, u[:3] + [-i for i in u[3:]], v[:9] + [-i for i in v[9:]], w / 2
            )
    for cut, u, g in doc["reserve"]:
        for v, d in integer_rays(expand(g, 9)):
            yield explicit_ray(cut, u, v, unit / d)


def verify(doc, cuts, pure=None):
    if doc["scheme"] != "pure-plus-frame-v1" or doc["cuts"] != cuts:
        raise ValueError("wrong primal certificate")
    scale = doc["scale"]
    c = doc["coefficient"]
    if not all(type(z) is int and z > 0 for z in (scale, c)):
        raise ValueError("bad positive coefficient")
    total = np.zeros((27, 27), dtype=object)
    nrays = 0
    for cut, u, v in doc["atoms"]:
        if (
            cut not in cuts
            or len(u) not in (3, 6)
            or len(v) != 3 * len(u)
            or not all(type(z) is int for z in u + v)
            or not any(u)
            or not any(v)
        ):
            raise ValueError("malformed biproduct")
        a, b = pair_vectors(u, v, cut)
        total += c * (np.outer(a, a) + np.outer(b, b))
        nrays += len(u) // 3
    for cut, u, g in doc["reserve"]:
        if (
            cut not in cuts
            or len(u) != 3
            or not all(type(z) is int for z in u)
            or not any(u)
        ):
            raise ValueError("bad reserve")
        k = expand(g, 9)
        kk = np.zeros((9, 9), dtype=object)
        for v, d in integer_rays(k):
            z = np.asarray(v, dtype=object)
            kk += np.outer(z, z) * Q(1, d)
            nrays += 1
        if not np.array_equal(k, kk):
            raise ValueError("reserve LDL failed")
        total += ambient(np.array(u, dtype=object), k, cut)
    s = Q(doc["s"])
    t = 27 * s / (13 + 27 * s)
    if (
        s < 0
        or not np.array_equal(
            DEN * s.denominator * total,
            scale
            * (s.denominator * (DEN * IDENTITY - P) + DEN * s.numerator * IDENTITY),
        )
        or str(t) != doc["threshold"]
        or doc["ray_count"] != nrays
    ):
        raise ValueError("exact primal identity failed")
    if pure is not None and pure != list(rays(doc)):
        raise ValueError("explicit pure transcript mismatch")
    return t


def save(doc):
    label = "".join(map(str, doc["cuts"]))
    p = CERT / f"pure_{label}.json"
    if p.exists() and Q(json.loads(p.read_text())["threshold"]) <= Q(doc["threshold"]):
        return
    pure = list(rays(doc))
    verify(doc, doc["cuts"], pure)
    p.write_text(json.dumps(doc, separators=(",", ":")) + "\n")
    (CERT / f"pure_rays_{label}.json.gz").write_bytes(
        gzip.compress(json.dumps(pure, separators=(",", ":")).encode(), mtime=0)
    )
