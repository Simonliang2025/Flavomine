import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def run_cmd(args):
    return subprocess.run(args, cwd=ROOT, text=True, capture_output=True, timeout=120)


def test_flavomine_help():
    result = run_cmd([sys.executable, "-m", "flavomine.cli", "-h"])
    assert result.returncode == 0
    assert "protein" in result.stdout
    assert "assign-family" in result.stdout


def test_flavomine_protein_help():
    result = run_cmd([sys.executable, "-m", "flavomine.cli", "protein", "-h"])
    assert result.returncode == 0
    assert "--fasta" in result.stdout
    assert "--outdir" in result.stdout


def test_flavomine_assign_family_help():
    result = run_cmd([sys.executable, "-m", "flavomine.cli", "assign-family", "-h"])
    assert result.returncode == 0
    assert "--pred" in result.stdout
    assert "--threads" in result.stdout


def test_example_files_exist():
    assert (ROOT / "examples" / "test_20.protein.faa").exists()
    assert (ROOT / "models" / "flavomine_protein_lgbm.strict_v1.joblib").exists()
