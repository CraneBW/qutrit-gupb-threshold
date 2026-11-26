"""Index the strongest exact brackets and identify their source certificates."""

import json
from fractions import Fraction as Q
from src.model import CERT, ROOT


def read(p):
    return json.loads(p.read_text())


def build():
    canonical = read(CERT / "canonical.json")
    k = min(range(3), key=lambda i: Q(canonical[i]["upper"]))
    bracket = [Q(canonical[k][key]) for key in ("lower", "upper")]
    result = {
        "canonical": {
            "cut": "ABC"[k],
            "epsilon": list(map(str, bracket)),
            "t": list(map(str, [q * 27 / 14 for q in bracket])),
        }
    }
    for cuts, name in (("012", "GME"), ("0", "A"), ("1", "B"), ("2", "C")):
        lower = max(
            (Q(r["threshold"]), p.name)
            for p in CERT.glob("witness*.json")
            if set((r := read(p))["cuts"]) == set(cuts)
        )
        upper = min(
            (Q(r["threshold"]), p.name, r["ray_count"])
            for p in (*CERT.glob("pure_*.json"), *CERT.glob("decomposition_*.json"))
            if (r := read(p))["cuts"] == list(map(int, cuts))
        )
        result[name] = {
            "lower": str(lower[0]),
            "upper": str(upper[0]),
            "width": str(upper[0] - lower[0]),
            "witness": lower[1],
            "decomposition": upper[1],
            "pure_ray_count": upper[2],
        }
    return result


def displayed_table(result):
    places = 12

    def decimal(q, upper):
        z = Q(q) * 10**places
        n = (
            -((-z.numerator) // z.denominator)
            if upper
            else z.numerator // z.denominator
        )
        whole, frac = divmod(n, 10**places)
        return f"{whole}.{frac:0{places}d}"

    rows = [
        "| Threshold | Lower endpoint | Upper endpoint | Pure states at the certified upper endpoint |",
        "|---|---:|---:|---:|",
    ]
    for k in ("GME", "A", "B", "C"):
        r = result[k]
        rows.append(
            f"| {k} | {decimal(r['lower'], False)} | {decimal(r['upper'], True)} | {r['pure_ray_count']} |"
        )
    return "\n".join(rows)


def update_notes(result):
    path = ROOT / "docs/PROOF_NOTES.md"
    text = path.read_text()
    a, b = "<!-- bounds-start -->", "<!-- bounds-end -->"
    left, tail = text.split(a)
    _, right = tail.split(b)
    path.write_text(left + a + "\n\n" + displayed_table(result) + "\n\n" + b + right)


if __name__ == "__main__":
    import argparse

    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--notes", action="store_true")
    cli.add_argument(
        "--hashes", action="store_true", help="seal the current certificate snapshot"
    )
    args = cli.parse_args()
    result = build()
    if args.notes:
        update_notes(result)
    (CERT / "thresholds.json").write_text(json.dumps(result, indent=2) + "\n")
    if args.hashes:
        from hashlib import sha256

        files = sorted([*CERT.glob("*.json"), *CERT.glob("*.json.gz")])
        manifest = "".join(
            f"{sha256(p.read_bytes()).hexdigest()}  {p.name}\n" for p in files
        )
        (CERT / "SHA256SUMS").write_text(manifest)
    for key, r in result.items():
        if key != "canonical":
            print(
                key,
                float(Q(r["lower"])),
                float(Q(r["upper"])),
                float(Q(r["width"])),
                r["pure_ray_count"],
            )
