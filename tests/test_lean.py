import os
import re
import subprocess

from src import lean_data, lean_primal, lean_tight, lean_witness
from src.model import ROOT


def test_embedded_lean_data_matches_delivered_certificates(tmp_path, monkeypatch):
    folder = tmp_path / "lean/Qutrit"
    folder.mkdir(parents=True)
    for module in (lean_data, lean_primal, lean_tight, lean_witness):
        monkeypatch.setattr(module, "ROOT", tmp_path)
        module.generate()
    for file in folder.iterdir():
        assert file.read_bytes() == (ROOT / "lean/Qutrit" / file.name).read_bytes()


def test_lean_kernel_and_every_public_theorem():
    base = ROOT / "lean"
    binpath = ROOT.parent / ".elan/toolchains/leanprover--lean4---v4.36.0/bin"
    env = dict(os.environ, PATH=str(binpath) + os.pathsep + os.environ["PATH"])

    def run(*args):
        r = subprocess.run(
            args, cwd=base, env=env, capture_output=True, text=True, check=True
        )
        return r.stdout + r.stderr

    assert "4.36.0" in run("lake", "env", "lean", "--version")
    assert "warning:" not in run("lake", "build")
    audit = run("lake", "env", "lean", "Audit.lean")
    assert all(
        s not in audit
        for s in ("warning:", "sorryAx", "Classical.choice", "ofReduceBool")
    )
    exports = set()
    for f in (base / "Qutrit").glob("*.lean"):
        text = f.read_text()
        assert not re.search(r"\b(sorry|admit|native_decide|axiom)\b", text)
        exports.update(re.findall(r"^theorem (\w+)", text, re.M))
    audited = set(re.findall(r"'Qutrit\.(\w+)'", audit))
    assert exports == audited
