"""Embed the strongest four witnesses for exact Lean trace-crossing checks."""

from fractions import Fraction as Q
import json
from src.lean_data import literal
from src.model import ROOT, CERT
from src.results import build


def generate():
    results = build()
    rows = []
    for k in ("GME", "A", "B", "C"):
        rec = results[k]
        w = json.loads((CERT / rec["witness"]).read_text())["w"]
        t = Q(rec["lower"])
        rows.append(f"  ⟨{literal(w)}, {t.numerator}, {t.denominator}⟩")
    text = (
        "import Qutrit.Witness\n\nset_option maxHeartbeats 0\nset_option maxRecDepth 100000\n\n"
        "namespace Qutrit\n\ndef lineWitnesses : Array LineWitness := #[\n"
        + ",\n".join(rows)
        + "\n]\n\ntheorem fourWitnessCrossings : lineWitnesses.all LineWitness.check = true := by\n"
        "  decide +kernel\n\nend Qutrit\n"
    )
    (ROOT / "lean/Qutrit/WitnessData.lean").write_text(text)


if __name__ == "__main__":
    generate()
