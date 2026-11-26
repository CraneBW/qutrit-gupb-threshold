"""Generate the finite data and row statements for the complex primal kernel replay."""

import json
from fractions import Fraction
from src.lean_data import literal
from src.model import ROOT, CERT
from src.pure_certificate import pair_vectors


def generate():
    d = json.loads((CERT / "pure_012.json").read_text())
    s = Fraction(d["s"])
    rows = [[] for _ in range(27)]
    for c, u, v in d["atoms"]:
        a, b = pair_vectors(u, v, c)
        for i, x in enumerate(rows):
            x.append(int(a[i]))
            if len(u) == 6:
                x.append(int(b[i]))

    def array(rs):
        return "#[\n  " + ",\n  ".join(rs) + "\n]"

    atoms = array(f"⟨{c}, {literal(u)}, {literal(v)}⟩" for c, u, v in d["atoms"])
    reserve = array(f"⟨{c}, {literal(u)}, {literal(v)}⟩" for c, u, v in d["reserve"])
    cov = array("[" + ",".join(map(str, row)) + "]" for row in rows)
    text = (
        f"import Qutrit.PureCheck\n\nset_option maxRecDepth 1000000\nset_option maxHeartbeats 0\n\nnamespace Qutrit\n\n"
        f"def tightAtoms : Array Atom := {atoms}\n\n"
        f"def tightReserve : Array Block := {reserve}\n\n"
        f"def tightRows : Array (List Int) := {cov}\n\n"
        f"def tightCoef : Int := {d['coefficient']}\ndef tightScale : Int := {d['scale']}\n"
        f"def tightNum : Int := {s.numerator}\ndef tightDen : Int := {s.denominator}\n\nend Qutrit\n"
    )
    (ROOT / "lean/Qutrit/TightData.lean").write_text(text)
    lines = [
        "import Qutrit.TightData",
        "",
        "set_option maxRecDepth 1000000",
        "set_option maxHeartbeats 0",
        "",
        "namespace Qutrit",
        "",
        "theorem tightRaysAndReserve :",
        "    (tightAtoms.all validAtom && tightReserve.all dominant &&",
        "     ipos tightCoef && ipos tightScale && ipos tightNum && ipos tightDen) = true := by",
        "  decide +kernel",
        "",
        "theorem tightRowsFromFactors : tabulate 27 (fun p =>",
        "    sameDigits (tightAtoms.toList.flatMap (fun r => r.amp p)) tightRows[p]!) = true := by",
        "  decide +kernel",
        "",
    ]
    for i in range(27):
        lines.extend(
            [
                f"private theorem row{i} : tightRow tightRows tightReserve tightCoef tightScale tightNum tightDen {i} = true := by",
                "  decide +kernel",
                "",
            ]
        )
    lines.extend(
        [
            "theorem tightPrimalMatrix (p : Fin 27) :",
            "    tightRow tightRows tightReserve tightCoef tightScale tightNum tightDen p = true := by",
            "  rcases p with ⟨n,h⟩",
            "  match n,h with",
        ]
    )
    lines.extend(f"  | {i},_ => exact row{i}" for i in range(27))
    lines.extend(["  | n+27,h => omega", "", "end Qutrit", ""])
    (ROOT / "lean/Qutrit/TightPrimal.lean").write_text("\n".join(lines))


if __name__ == "__main__":
    generate()
