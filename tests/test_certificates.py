import gzip
import json
from fractions import Fraction as Q

import numpy as np
import pytest
from src import (
    algebraic,
    canonical,
    contact,
    decomposition,
    extension,
    pure_certificate,
    third_extension,
)
from src.model import CERT
from src.results import build


def read(path):
    return json.loads(path.read_text())


@pytest.mark.parametrize("k", range(3))
def test_canonical_and_unique_contact(k):
    data = read(CERT / "canonical.json")
    lo, hi = canonical.verify(data[k], k)
    assert hi - lo == Q(1, 10**52)
    doc = read(CERT / "contacts.json")[k]
    contact.verify(doc, data)
    assert all(
        Q(doc["bounds"][i + 1]) - Q(doc["bounds"][i]) == Q(2, 10**32) for i in (0, 2)
    )


def test_algebraic_height_exclusions():
    doc = read(CERT / "algebraic.json")
    algebraic.verify(doc)
    assert all(len(r["basis"]) == 6 and r["height"] >= 23041 for r in doc)


@pytest.mark.parametrize(
    "path", sorted(CERT.glob("witness*.json")), ids=lambda p: p.stem
)
def test_exact_complex_witness(path):
    doc = read(path)
    cuts = list(map(int, path.stem.split("_")[-1]))
    verifier = (
        extension.verify
        if doc["scheme"] == "complex-two-copy-v1"
        else third_extension.verify
    )
    assert verifier(doc, cuts) > 0


@pytest.mark.parametrize(
    "path", sorted(CERT.glob("decomposition_*.json")), ids=lambda p: p.stem
)
def test_block_upper_and_explicit_pure_rays(path):
    doc = read(path)
    transcript = CERT / (path.name.replace("decomposition_", "rays_") + ".gz")
    pure = json.loads(gzip.decompress(transcript.read_bytes()))
    assert 0 < decomposition.verify(doc, doc["cuts"], pure) < 1
    assert len(pure) == doc["ray_count"]


@pytest.mark.parametrize("path", sorted(CERT.glob("pure_*.json")), ids=lambda p: p.stem)
def test_exact_pure_upper_and_trace_one_portions(path):
    doc = read(path)
    rows = json.loads(
        gzip.decompress(
            (CERT / (path.name.replace("pure_", "pure_rays_") + ".gz")).read_bytes()
        )
    )
    assert 0 < pure_certificate.verify(doc, doc["cuts"], rows) < 1
    assert len(rows) == doc["ray_count"]
    assert sum(Q(r[4]) for r in rows) == 1
    assert all(Q(r[4]) > 0 for r in rows)


def test_tampering_is_rejected():
    r = read(CERT / "witness_0.json")
    r["cuts"]["0"]["gv"][0] = -1
    with pytest.raises(ValueError):
        extension.verify(r, [0])
    d = read(CERT / "pure_012.json")
    d["atoms"][0][1][0] += 1
    with pytest.raises(ValueError):
        pure_certificate.verify(d, [0, 1, 2])


def test_conjugate_pair_sign_and_density_normalization():
    from src.model import cut_order
    from sympy import I as imag, Matrix, kronecker_product

    u = [1, 3, -1, 2, -4, 3]
    v = [i - 6 for i in range(18)]
    z = kronecker_product(
        Matrix([u[i] + imag * u[3 + i] for i in range(3)]),
        Matrix([v[i] + imag * v[9 + i] for i in range(9)]),
    )
    for cut in range(3):
        x, y = pure_certificate.pair_vectors(u, v, cut)
        ix = cut_order(cut)
        assert list(x[ix]) == [i.expand().as_real_imag()[0] for i in z]
        assert list(y[ix]) == [i.expand().as_real_imag()[1] for i in z]


def test_exact_threshold_order_and_widths():
    r = build()
    assert r == read(CERT / "thresholds.json")
    assert r["canonical"]["cut"] == "B"
    assert Q(r["canonical"]["t"][1]) * 17 < Q(r["GME"]["lower"])
    assert all(
        Q(r[a]["upper"]) < Q(r[b]["lower"])
        for a, b in zip(("GME", "B", "A"), ("B", "A", "C"))
    )
    assert Q(0) < Q(r["GME"]["width"]) < Q(3, 10**6)
    assert all(0 < Q(r[k]["width"]) < Q(1, 10**8) for k in "ABC")


@pytest.mark.parametrize("k", range(3))
def test_independent_inverse_and_contact_curvature(k):
    from src.schur_bounds import curvature

    c = read(CERT / "contacts.json")[k]
    r = read(CERT / "canonical.json")[k]
    h, det = curvature(k, c, r)
    h_floor, det_floor = [(5752, 66674260), (12818, 137140928), (6490, 56060559)][k]
    assert h > h_floor and det > det_floor


def test_cut_portions_and_expanded_gaussian_rational_sum():
    from src.pure_certificate import pair_vectors
    from src.portions import portions
    from src.model import density

    d = read(CERT / "pure_012.json")
    result = read(CERT / "sigma_012.json")
    assert result == portions(d)
    den = result["common_denominator"]
    rows = json.loads(gzip.decompress((CERT / "pure_rays_012.json.gz").read_bytes()))
    sr = [np.zeros((27, 27), dtype=object) for _ in range(3)]
    si = [np.zeros((27, 27), dtype=object) for _ in range(3)]
    for c, u, v, coefficient, _ in rows:
        x, y = pair_vectors(u, v, c)
        sr[c] += (np.outer(x, x) + np.outer(y, y)) * Q(coefficient)
        if len(u) == 6:
            si[c] += (np.outer(y, x) - np.outer(x, y)) * Q(coefficient)
    for i, part in enumerate(result["cuts"].values()):
        assert not np.any(si[i])
        assert np.array_equal(sr[i] * den, extension.expand(part["upper_triangle"], 27))
    assert np.array_equal(sum(sr), density(d["threshold"]))
