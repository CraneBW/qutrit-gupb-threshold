"""Exact rational primal certificates. K is an integer positive-definite 9x9 matrix."""

import gzip
import json
from fractions import Fraction as Q

import numpy as np

from src.extension import compress, expand
from src.model import CERT, DEN, IDENTITY, P, blocks, pt, unblocks


def integer_rays(k):
    """Fraction-free LDL. Each term is vv^T / d with v integral, d > 0."""
    a = k.copy()
    n = len(k)
    old = 1
    for i in range(n):
        p = int(a[0, 0])
        if p <= 0:
            raise ValueError("nonpositive pure-state coefficient pivot")
        yield [0] * i + list(map(int, a[:, 0])), old * p
        a = (p * a[1:, 1:] - a[1:, :1] * a[:1, 1:]) // old
        old = p


def ambient(u, k, cut):
    if len(u) == 3:
        return unblocks(np.outer(u, u)[:, :, None, None] * k[None, None, :, :], cut)
    x, y = u[:3], u[3:]
    re = np.outer(x, x) + np.outer(y, y)
    im = np.outer(y, x) - np.outer(x, y)
    d = k[:9, :9] + k[9:, 9:]
    f = k[:9, 9:] - k[9:, :9]
    return unblocks(re[:, :, None, None] * d + im[:, :, None, None] * f, cut)


def verify(doc, cuts, pure=None):
    if doc["scheme"] != "integer-ldl-v1" or set(doc["cuts"]) != set(cuts):
        raise ValueError("wrong primal cone")
    scale = doc["scale"]
    s = Q(doc["s"])
    if type(scale) is not int or scale <= 0 or s < 0:
        raise ValueError("invalid scale")
    total = np.zeros((27, 27), dtype=object)
    count = 0
    trace = Q(13) + 27 * s
    for row in doc["blocks"]:
        cut, u, entries = row
        if (
            cut not in cuts
            or len(u) not in (3, 6)
            or not all(type(i) is int for i in u)
            or not any(u)
        ):
            raise ValueError("invalid ray")
        k = expand(entries, 3 * len(u))
        check = np.zeros(k.shape, dtype=object)
        for v, d in integer_rays(k):
            check += np.outer(np.array(v, dtype=object), np.array(v, dtype=object)) * Q(
                1, d
            )
            if pure is not None:
                wgt = Q(1, scale * d) / trace
                from src.pure_certificate import explicit_ray

                pair = expanded_rays(cut, u, v, wgt, explicit_ray)
                if pure[count : count + len(pair)] != pair:
                    raise ValueError("explicit ray transcript mismatch")
            count += len(u) // 3
        if not np.array_equal(check, k):
            raise ValueError("LDL expansion mismatch")
        total += ambient(np.array(u, dtype=object), k, cut)
    if pure is not None and len(pure) != count:
        raise ValueError("incorrect ray count")
    if not np.array_equal(
        total * DEN * s.denominator,
        scale * ((DEN * IDENTITY - P) * s.denominator + DEN * s.numerator * IDENTITY),
    ):
        raise ValueError("density matrix identity failed")
    t = 27 * s / trace
    if (
        str(t) != doc["threshold"]
        or sum(3 * len(z[1]) * (1 if len(z[1]) == 3 else 2) for z in doc["blocks"])
        != doc["ray_count"]
    ):
        raise ValueError("normalization mismatch")
    return t


def add_reserve(approx, cuts, residual):
    """Repay the exact residual in a spanning real product frame using white noise."""
    sym_sum = residual + sum(pt(residual, c) for c in range(3))
    noise = 0
    for cut in cuts:
        r = (
            6 * residual
            if len(cuts) == 1
            else 3 * (residual + pt(residual, cut)) - sym_sum
        )
        b = blocks(r, cut)
        if not np.array_equal(b, b.swapaxes(0, 1)):
            raise ValueError("residual outside the specified cut span")
        mat = []
        eye = np.eye(3, dtype=int)
        for i in range(3):
            mat.append((eye[i], b[i, i] - sum(b[i, j] for j in range(3) if i != j)))
            for j in range(i):
                mat.append((eye[i] + eye[j], b[i, j].copy()))
                mat.append((eye[i] - eye[j], np.zeros((9, 9), dtype=object)))
        h = max(
            1,
            *(
                1 + sum(map(abs, row)) - abs(row[j]) - row[j]
                for _, k in mat
                for j, row in enumerate(k)
            ),
        )
        noise += 5 * h
        for u, k in mat:
            k = k.copy()
            k[np.diag_indices(9)] += h
            approx.append([cut, u.tolist(), compress(k)])
    return noise


def rationalize(cuts, s0, items):
    # All repairs remain exact after the initial candidate is rounded.
    from src.exact import positive_definite

    scale = DEN * 10**24
    s_num = round(scale * s0)
    residual = (scale // DEN) * (DEN * IDENTITY - P) + s_num * IDENTITY
    approx = []
    for cut, u, gram in items:
        u = np.array(u, dtype=object)
        if np.trace(gram) < 1e-10:
            continue
        scaled = (gram + gram.T) * (scale / (2 * int(u @ u)))
        k = np.array([[int(round(v)) for v in row] for row in scaled], dtype=object)
        # Compute a candidate shift cheaply, then verify or enlarge it exactly.
        shift = max(16, 16 - int(np.floor(np.linalg.eigvalsh(k.astype(float))[0])))
        while True:
            fixed = k.copy()
            fixed[np.diag_indices(len(fixed))] += shift
            if positive_definite(fixed):
                break
            shift *= 2
        residual -= ambient(u, fixed, cut)
        approx.append([cut, u.tolist(), compress(6 * fixed)])
    extra = add_reserve(approx, cuts, residual)
    scale *= 6
    s = Q(6 * s_num + extra, scale)
    t = 27 * s / (13 + 27 * s)
    cert = {
        "scheme": "integer-ldl-v1",
        "cuts": cuts,
        "scale": scale,
        "s": str(s),
        "threshold": str(t),
        "ray_count": sum(3 * len(u) * (1 if len(u) == 3 else 2) for _, u, _ in approx),
        "blocks": approx,
    }
    verify(cert, cuts)
    return cert


def expanded_rays(c, u, v, weight, record):
    if len(u) == 3:
        return [record(c, u, v, weight)]
    return [
        record(c, u, v, weight / 2),
        record(c, u[:3] + [-x for x in u[3:]], v[:9] + [-x for x in v[9:]], weight / 2),
    ]


def all_rays(doc):
    from src.pure_certificate import explicit_ray

    trace = 13 + 27 * Q(doc["s"])
    for c, u, k in doc["blocks"]:
        for v, d in integer_rays(expand(k, 3 * len(u))):
            yield from expanded_rays(
                c, u, v, Q(1, doc["scale"] * d) / trace, explicit_ray
            )


def save(doc, suffix=""):
    label = "".join(map(str, doc["cuts"])) + suffix
    p = CERT / f"decomposition_{label}.json"
    if p.exists() and Q(json.loads(p.read_text())["threshold"]) <= Q(doc["threshold"]):
        return
    pure = list(all_rays(doc))
    verify(doc, doc["cuts"], pure)
    p.write_text(json.dumps(doc, separators=(",", ":")) + "\n")
    (CERT / f"rays_{label}.json.gz").write_bytes(
        gzip.compress(json.dumps(pure, separators=(",", ":")).encode(), mtime=0)
    )
