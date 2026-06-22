import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
EXAMPLE = ROOT / "examples" / "plot_example" / "flavomine_family_assignment.small.tsv"
COUNTS = ROOT / "examples" / "plot_example" / "expression_counts.small.tsv"
META = ROOT / "examples" / "plot_example" / "sample_metadata.small.tsv"


def run_cmd(args):
    return subprocess.run(args, cwd=ROOT, text=True, capture_output=True, check=True)


def test_plot_help():
    result = run_cmd([sys.executable, "-m", "flavomine.cli", "plot", "-h"])
    assert "family-assignment" in result.stdout
    help_text = result.stdout.lower()
    assert "differential" in help_text
    assert "expression" in help_text


def test_plot_without_counts(tmp_path):
    outdir = tmp_path / "plot_no_counts"
    run_cmd(
        [
            sys.executable,
            "-m",
            "flavomine.cli",
            "plot",
            "--family-assignment",
            str(EXAMPLE),
            "--outdir",
            str(outdir),
            "--topn",
            "2",
            "--show-topn",
            "1",
        ]
    )
    assert (outdir / "flavomine_plot_ranked_candidates.tsv").exists()
    assert (outdir / "flavomine_plot_top_pathway_genes.tsv").exists()
    assert (outdir / "flavomine_plot_pathway_summary.tsv").exists()
    assert list(outdir.glob("plot.map00941.*.png"))


def test_plot_with_counts(tmp_path):
    outdir = tmp_path / "plot_counts"
    run_cmd(
        [
            sys.executable,
            "-m",
            "flavomine.cli",
            "plot",
            "--family-assignment",
            str(EXAMPLE),
            "--counts",
            str(COUNTS),
            "--meta",
            str(META),
            "--outdir",
            str(outdir),
            "--topn",
            "2",
            "--show-topn",
            "1",
        ]
    )
    assert (outdir / "flavomine_plot_ranked_candidates.tsv").exists()
    assert (outdir / "flavomine_plot_expression_summary.tsv").exists()
    assert (outdir / "flavomine_plot_top_pathway_genes.tsv").exists()
    assert (outdir / "flavomine_plot_pathway_summary.tsv").exists()
    assert list(outdir.glob("plot.map00942.*.pdf"))
