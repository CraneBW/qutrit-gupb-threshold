"""Exact Table I data, in computational order |a,b,c> = 9a+3b+c."""

from fractions import Fraction
from functools import reduce
from math import lcm
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
CERT = ROOT / "certificates"
TABLE = (
    ((0, -1, 2), (0, 0, 1), (1, 0, 0)),
    ((1, 0, 0), (1, -1, -2), (2, 1, -1)),
    ((0, 2, -1), (1, 0, 0), (2, 1, -1)),
    ((0, 1, 0), (0, -1, 2), (0, 1, 0)),
    ((1, 2, 1), (1, 0, -1), (1, 0, 2)),
    ((1, 0, 0), (1, -1, 1), (1, 3, 0)),
    ((1, -1, 1), (1, 0, 0), (3, -1, 5)),
    ((1, 0, -1), (1, 0, -1), (0, 1, 1)),
    ((0, 0, 1), (0, 1, 0), (1, 1, 0)),
    ((1, 0, -1), (1, 1, 0), (-1, 1, -1)),
    ((1, -1, -2), (1, -1, 1), (0, 0, 1)),
    ((1, -1, 1), (0, 2, -1), (0, 0, 1)),
    ((1, 1, 0), (1, 2, 1), (0, 1, 1)),
    ((0, 1, 0), (0, 1, 0), (1, 0, 0)),
)
VECTORS = [reduce(np.kron, row).astype(object) for row in TABLE]
NORMS = [int(v @ v) for v in VECTORS]
DEN = lcm(*NORMS)
P = sum(np.outer(v, v) * (DEN // n) for v, n in zip(VECTORS, NORMS))
IDENTITY = np.eye(27, dtype=int).astype(object)


def cut_order(cut):
    """Labels in single-party-first order, with the other parties in ABC order."""
    return np.moveaxis(np.arange(27).reshape(3, 3, 3), cut, 0).ravel()


def blocks(w, cut):
    ix = cut_order(cut)
    return w[np.ix_(ix, ix)].reshape(3, 9, 3, 9).transpose(0, 2, 1, 3)


def unblocks(b, cut):
    inv = np.argsort(cut_order(cut))
    return b.transpose(0, 2, 1, 3).reshape(27, 27)[np.ix_(inv, inv)]


def pt(w, cut):
    return w.reshape((3,) * 6).swapaxes(cut, cut + 3).reshape(27, 27)


def density(t):
    t = Fraction(t)
    return (DEN * IDENTITY - P) * ((1 - t) / (13 * DEN)) + IDENTITY * (t / 27)


def crossing(w):
    """Zero of tr(W rho_t), requiring a genuinely detecting slope."""
    a = Fraction(int(np.sum(w * (DEN * IDENTITY - P))), 13 * DEN)
    b = Fraction(int(w.trace()), 27)
    if not a < 0 < b:
        raise ValueError("witness must detect the origin and have positive trace")
    return -a / (b - a)
