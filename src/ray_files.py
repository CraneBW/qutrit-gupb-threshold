"""Regenerate the human-readable, gzip-compressed explicit rational ray transcripts."""

import gzip
import json
from src.decomposition import all_rays
from src.model import CERT
from src.pure_certificate import rays


def write_all():
    for p in sorted(CERT.glob("*.json")):
        if p.name.startswith("decomposition_"):
            target = p.name.replace("decomposition_", "rays_") + ".gz"
            gen = all_rays
        elif p.name.startswith("pure_"):
            target = p.name.replace("pure_", "pure_rays_") + ".gz"
            gen = rays
        else:
            continue
        rows = list(gen(json.loads(p.read_text())))
        (CERT / target).write_bytes(
            gzip.compress(json.dumps(rows, separators=(",", ":")).encode(), mtime=0)
        )


if __name__ == "__main__":
    write_all()
