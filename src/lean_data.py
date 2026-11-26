"""Render literal data for kernel evaluation. Formulas and kernel checkers live in Lean."""

from src.model import ROOT, P, TABLE, DEN, NORMS


def literal(x):
    if isinstance(x, (tuple, list)):
        return "#[" + ", ".join(map(literal, x)) + "]"
    return str(int(x))


def generate():
    (ROOT / "lean/Qutrit/Data.lean").write_text(
        "import Std\n\nnamespace Qutrit\n\n"
        + "def localData : Array (Array (Array Int)) := #[\n  "
        + ",\n  ".join(map(literal, TABLE))
        + "\n]\n\n"
        + "def weights : Array Int := "
        + literal([DEN // x for x in NORMS])
        + "\n\n"
        + "def numerator : Array (Array Int) := #[\n  "
        + ",\n  ".join(literal(row) for row in P.tolist())
        + "\n]\n\nend Qutrit\n"
    )


if __name__ == "__main__":
    generate()
