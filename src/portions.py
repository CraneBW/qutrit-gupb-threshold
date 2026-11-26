"""Exact three matrices at the strongest stored primal endpoint, in ABC order."""

from fractions import Fraction as Q
from math import gcd
import json
import numpy as np

from src.decomposition import ambient
from src.extension import compress, expand
from src.model import CERT
from src.pure_certificate import pair_vectors, rays


def portions(doc):
    totals = [np.zeros((27, 27), dtype=object) for _ in range(3)]
    for c, u, v in doc["atoms"]:
        a, b = pair_vectors(u, v, c)
        totals[c] += doc["coefficient"] * (np.outer(a, a) + np.outer(b, b))
    for c, u, k in doc["reserve"]:
        totals[c] += ambient(np.array(u, dtype=object), expand(k, 9), c)
    factor = Q(1, doc["scale"]) / (13 + 27 * Q(doc["s"]))
    den = factor.denominator
    numer = [t * factor.numerator for t in totals]
    divisor = gcd(den, *(int(v) for t in numer for v in t.flat))
    den //= divisor
    counts = [0, 0, 0]
    for c, *_ in rays(doc):
        counts[c] += 1
    result = {}
    for i, t in enumerate(numer):
        t = t // divisor
        result["ABC"[i]] = {
            "upper_triangle": compress(t),
            "trace": str(Q(t.trace(), den)),
            "ray_count": counts[i],
        }
    return {"threshold": doc["threshold"], "common_denominator": den, "cuts": result}


if __name__ == "__main__":
    d = json.loads((CERT / "pure_012.json").read_text())
    (CERT / "sigma_012.json").write_text(
        json.dumps(portions(d), separators=(",", ":")) + "\n"
    )
