"""Embed an exact real primal certificate. The Lean checker rebuilds all entries."""

import json
from fractions import Fraction
from src.lean_data import literal
from src.model import ROOT, CERT


def generate():
    doc = json.loads((CERT / "decomposition_012.json").read_text())
    s = Fraction(doc["s"])
    rows = [f"  ⟨{cut}, {literal(u)}, {literal(k)}⟩" for cut, u, k in doc["blocks"]]
    header = (
        "import Qutrit.Primal\n\nset_option maxHeartbeats 0\n"
        "set_option maxRecDepth 1000000\n\nnamespace Qutrit\n\n"
        "def realBlocks : Array Block := #[\n" + ",\n".join(rows) + "\n]\n\n"
        f"def primalScale : Int := {doc['scale']}\n"
        f"def primalNum : Int := {s.numerator}\n"
        f"def primalDen : Int := {s.denominator}\n\nend Qutrit\n"
    )
    (ROOT / "lean/Qutrit/RealBlocks.lean").write_text(header)
    # Each row has its own kernel reduction budget and produces a small proof.
    # The public theorem covers all 27 rows with an explicit finite case split.
    lines = [
        "import Qutrit.RealBlocks",
        "",
        "set_option maxHeartbeats 0",
        "set_option maxRecDepth 1000000",
        "",
        "namespace Qutrit",
        "",
    ]
    for p in range(27):
        lines.extend(
            [
                f"private theorem row{p} : primalRow realBlocks primalScale primalNum primalDen {p} = true := by",
                "  decide +kernel",
                "",
            ]
        )
    lines.extend(
        [
            "theorem realPrimalMatrix (p : Fin 27) :",
            "    primalRow realBlocks primalScale primalNum primalDen p = true := by",
            "  rcases p with ⟨n,h⟩",
            "  match n,h with",
        ]
    )
    for p in range(27):
        lines.append(f"  | {p},_ => exact row{p}")
    lines.extend(["  | n+27,h => omega", "", "end Qutrit", ""])
    (ROOT / "lean/Qutrit/RealPrimal.lean").write_text("\n".join(lines))


if __name__ == "__main__":
    generate()
