import re
from fractions import Fraction as Q
from itertools import product

import numpy as np
from src.model import DEN, IDENTITY, P, ROOT, TABLE, VECTORS, cut_order, density, pt
from src.exact import integer_gram, positive_definite


def test_table_independently_transcribed_from_end_matter():
    text = (ROOT / "references/2608.12785_src/main.tex").read_text()
    for k, label in enumerate("ABC"):
        mat = re.search(r"^" + label + r" = \[\n([^\]]+)\];", text, re.M)[1]
        cols = list(
            zip(*[list(map(int, row.split())) for row in mat.strip().split(";")])
        )
        assert cols == [r[k] for r in TABLE]
    assert DEN == 2520
    assert all(v @ w == 0 for i, v in enumerate(VECTORS) for w in VECTORS[:i])
    assert np.array_equal(P @ P, DEN * P)
    assert np.array_equal(P, P.T)
    assert P.trace() == 14 * DEN


def test_pt_rho_and_block_order():
    for k in range(3):
        assert np.array_equal(pt(P, k), P)
        ix = cut_order(k).reshape(3, 9)
        for a, b, c in product(range(3), repeat=3):
            z = [a, b, c]
            i = z.pop(k)
            assert ix[i, 3 * z[0] + z[1]] == 9 * a + 3 * b + c
    assert density(0).trace() == density(1).trace() == 1
    assert np.array_equal(density(1), IDENTITY * Q(1, 27))


def test_universal_real_reduction_counterexample():
    # Gaussian integer multiplication avoids normalization radicals.
    def mul(z, w):
        a, b = z
        c, d = w
        return a * c - b * d, a * d + b * c

    # J(1,i)=(-i,1); <(1,i),J(1,i)>=-2i and squared norm is 2.
    e = (0, -2)
    assert mul(e, e) == (-4, 0)
    assert Q(-4, 2 * 2) == -1
    from sympy import Matrix, symbols

    x = Matrix(symbols("x:3", real=True))
    j = Matrix([[0, -1, 0], [1, 0, 0], [0, 0, 0]])
    assert (x.T * j * x)[0].expand() == 0


def test_exact_positivity_rejects_bad_matrices():
    a = np.array([[10**150, 10**150 - 1], [10**150 - 1, 10**150]], dtype=object)
    assert positive_definite(a)
    a[1, 1] -= 2
    assert not positive_definite(a)
    big = np.eye(41, dtype=int).astype(object) * 1001
    big[0, 1] = big[1, 0] = 1000
    assert positive_definite(big)
    big[0, 0] = 0
    assert not integer_gram(big) and not positive_definite(big)


def test_padding_exact_identities():
    for d in (27, 36, 64, 250):
        for t in (Q(0), Q(1, 39), Q(2, 3), Q(1)):
            core = (1 - t) + 27 * t / d
            base = 27 * t / d / core
            assert d * base / (27 * (1 - base) + d * base) == t
            assert np.array_equal(
                core * density(base), (1 - t) * density(0) + (t / d) * IDENTITY
            )
        e = Q(1, 831)
        assert (d * e / (d - 13)) * Q(d - 13, d) == e


def test_four_real_coordinates_retain_the_imaginary_skew_term():
    from src.complex_charts import real_contraction
    from src.model import blocks

    j = np.zeros((3, 3), dtype=object)
    skew = np.zeros((9, 9), dtype=object)
    j[1, 0] = skew[1, 0] = 1
    j[0, 1] = skew[0, 1] = -1
    w = np.kron(j, skew)
    a = real_contraction(blocks(w, 0), [1, 0, 0], [0, 1, 0])
    v = np.zeros(18, dtype=object)
    v[0] = v[10] = 1
    assert v @ a @ v == -4 and np.array_equal(a, a.T)


def test_complex_chart_cover_of_identity():
    from src.complex_charts import covers_strict

    assert covers_strict(IDENTITY, 0, max_depth=1) == 48
