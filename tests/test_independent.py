import subprocess
from src.independent import transcript
from src.model import ROOT


def test_separate_gmp_reconstruction(tmp_path):
    exe = tmp_path / "audit"
    subprocess.run(
        [
            "g++",
            "-std=c++17",
            "-O3",
            "-Wall",
            "-Wextra",
            "-Werror",
            "-pedantic",
            str(ROOT / "src/audit.cpp"),
            "-lgmpxx",
            "-lgmp",
            "-o",
            str(exe),
        ],
        check=True,
    )
    result = subprocess.run(
        [str(exe)], input=transcript(), text=True, capture_output=True, check=True
    )
    assert result.stdout.count("square leaves") == 3
    assert result.stdout.count("pure certificate") == 4
    assert result.stdout.count("complex Gram certificate") >= 5
