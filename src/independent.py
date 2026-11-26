"""Translate certificate JSON tokens without matrix arithmetic for the independent GMP path."""

import json
from src.model import CERT


def records():
    yield "canonical"
    for r in json.loads((CERT / "canonical.json").read_text()):
        yield [r["lower"], r["upper"], *r["u"], *r["v"]]
    for p in sorted(CERT.glob("witness*.json")):
        r = json.loads(p.read_text())
        copies = {
            "complex-two-copy-v1": 2,
            "complex-three-copy-v1": 3,
            "complex-four-copy-v1": 4,
        }[r["scheme"]]
        yield ["witness", copies, len(r["cuts"]), r["threshold"]]
        yield r["w"]
        for cut, gs in r["cuts"].items():
            yield cut
            for name in (
                ("gv", "g1")
                if copies == 2
                else (("v", "x", "xv", "xx") if copies == 4 else ("v", "x", "xv"))
            ):
                yield gs[name]
    for p in sorted(CERT.glob("pure_*.json")):
        r = json.loads(p.read_text())
        yield [
            "pure",
            r["scale"],
            r["coefficient"],
            r["s"],
            r["threshold"],
            sum(1 << k for k in r["cuts"]),
            len(r["atoms"]),
            len(r["reserve"]),
        ]
        for c, u, v in r["atoms"]:
            yield [c, len(u), *u, *v]
        for c, u, k in r["reserve"]:
            yield [c, *u, *k]


def transcript():
    return (
        "\n".join(
            " ".join(map(str, row)) if isinstance(row, list) else row
            for row in records()
        )
        + "\n"
    )


if __name__ == "__main__":
    print(transcript(), end="")
