# FlavoMine

FlavoMine is a protein-language-model-based command-line toolkit for prioritizing flavonoid biosynthetic and modifying enzyme candidates from plant proteomes.

## What FlavoMine Does

FlavoMine-Protein has two user-facing steps.

`flavomine protein` uses ESM2 protein embeddings and a trained LightGBM classifier to assign each input protein a `FlavoProtein_score`.

`flavomine assign-family` provides interpretable enzyme family and pathway branch labels for FlavoMine candidates using a curated positive reference set.

Important boundaries:

- `FlavoProtein_score` is a candidate prioritization score, not direct biochemical evidence.
- `assign-family` is an interpretability layer based on curated reference comparison, not functional validation.
- UGT family assignment does not prove UFGT activity.
- For publication-level biological claims, combine FlavoMine with domain checks, phylogeny, expression evidence and biochemical or genetic validation.

## Installation

### From GitHub

```bash
git clone https://github.com/simonliangyl123/FlavoMine.git
cd FlavoMine
conda create -n flavomine python=3.10 -y
conda activate flavomine
pip install -e .
```

This is the recommended installation route until the first PyPI and conda-forge releases are published.

### From PyPI

Planned. This package is not available from PyPI until a release is uploaded:

```bash
pip install flavomine
```

### From conda-forge

Planned. This package is not available from conda-forge until the recipe is accepted:

```bash
conda install -c conda-forge flavomine
```

## External Dependency: DIAMOND

`flavomine assign-family` requires DIAMOND. Install it with conda:

```bash
conda install -c bioconda diamond
```

or:

```bash
conda install -c conda-forge -c bioconda diamond
```

FlavoMine does not assume that DIAMOND is already available in `PATH`.

## Quick Start

Step 1: score proteins with FlavoMine-Protein.

```bash
flavomine protein \
  --fasta examples/test_20.protein.faa \
  --outdir examples/test_20_out \
  --device cpu \
  --batch-size 1 \
  --threshold 0.95
```

Step 2: assign enzyme family and pathway branch labels.

```bash
flavomine assign-family \
  --fasta examples/test_20.protein.faa \
  --pred examples/test_20_out/flavomine_protein_predictions.tsv \
  --outdir examples/test_20_out \
  --threshold 0.95 \
  --threads 4
```

## Expected Outputs

`flavomine protein` writes:

- `flavomine_protein_predictions.tsv`
- `flavomine_protein_candidates.high_confidence.tsv`
- `flavomine_protein_candidates.high_medium_confidence.tsv`
- `flavomine_protein_candidates.score_ge_0.20.tsv`
- `flavomine_protein_summary.json`
- `input.esm2_embedding.npz`
- `input.esm2_embedding.ids.tsv`

`flavomine assign-family` writes:

- `flavomine_family_assignment.tsv`
- `flavomine_family_assignment.high_confidence.tsv`
- `flavomine_family_summary.tsv`
- `flavomine_family_reference.diamond.tsv`
- `flavomine_assign_family.sanitized.fasta`
- `flavomine_assign_family.sanitize_report.tsv`
- `flavomine_assign_family.log`

## Output Columns

Main columns in `flavomine_protein_predictions.tsv`:

- `query_id`: input protein identifier
- `FlavoProtein_score`: candidate prioritization score
- `FlavoMine_candidate`: whether the score passes the selected threshold
- `FlavoMine_confidence_tier`: score-based confidence tier
- `prediction`: binary threshold label
- `confidence_tier`: score-based confidence tier
- `sequence_length`: input sequence length before truncation
- `truncated`: whether the sequence was truncated for ESM2 embedding
- `original_header`: original FASTA header

Main columns in `flavomine_family_assignment.tsv`:

- `query_id`
- `FlavoProtein_score`
- `predicted_enzyme_family`
- `predicted_pathway_branch`
- `family_assignment_confidence`
- `best_ref_id`
- `best_pident`
- `best_qcov`
- `best_scov`
- `best_evalue`
- `best_bitscore`

## Score Interpretation

Default interpretation:

- `FlavoProtein_score >= 0.98`: very high confidence / conservative mode
- `FlavoProtein_score >= 0.95`: high confidence / candidate-discovery mode
- `FlavoProtein_score >= 0.90`: medium confidence
- `FlavoProtein_score >= 0.20`: low-confidence candidate pool
- `FlavoProtein_score < 0.20`: unlikely flavonoid enzyme candidate

Recommended threshold for candidate discovery: `0.95`.

Recommended conservative threshold: `0.98`.

## Example Biological Interpretation

If a protein has:

```text
FlavoProtein_score = 0.999
predicted_enzyme_family = UGT
predicted_pathway_branch = anthocyanin_branch
family_assignment_confidence = High
```

then it can be described as:

```text
a high-confidence anthocyanin-branch UGT candidate
```

Do not describe it as:

```text
a confirmed UFGT or experimentally validated enzyme
```

without additional evidence.

## Pathway Plotting and Candidate Prioritization

`flavomine plot` integrates:

- `FlavoProtein_score`
- family assignment confidence
- reference identity and coverage
- optional expression counts

It writes ranked candidate tables, top pathway-step gene tables, and original schematic figures for `map00941`, `map00942`, `map00943`, and `map00944`.

`flavomine plot` is optional. It starts from `flavomine_family_assignment.tsv`; it does not run ESM2, LightGBM, DIAMOND or differential-expression analysis.

Without an expression matrix:

```bash
flavomine plot \
  --family-assignment FlavoMine_out/flavomine_family_assignment.tsv \
  --outdir FlavoMine_plot_out
```

With an expression matrix:

```bash
flavomine plot \
  --family-assignment FlavoMine_out/flavomine_family_assignment.tsv \
  --counts expression_counts.tsv \
  --outdir FlavoMine_plot_out \
  --topn 3 \
  --show-topn 1
```

`--expression` and `--fpkm` are accepted aliases for `--counts`; the matrix may contain raw counts, FPKM or TPM-like values. No differential expression analysis is performed.

With sample metadata:

```bash
flavomine plot \
  --family-assignment FlavoMine_out/flavomine_family_assignment.tsv \
  --counts expression_counts.tsv \
  --meta sample_metadata.tsv \
  --outdir FlavoMine_plot_out \
  --topn 3
```

Minimal example:

```bash
flavomine plot \
  --family-assignment examples/plot_example/flavomine_family_assignment.small.tsv \
  --counts examples/plot_example/expression_counts.small.tsv \
  --meta examples/plot_example/sample_metadata.small.tsv \
  --outdir examples/plot_example_out \
  --topn 2 \
  --show-topn 1 \
  --combined-figure \
  --highlight-genes GeneUGT
```

Main outputs:

- `flavomine_plot_ranked_candidates.tsv`
- `flavomine_plot_pathway_step_candidates.tsv`
- `flavomine_plot_top_pathway_genes.tsv`
- `flavomine_plot_pathway_summary.tsv`
- `flavomine_plot_expression_summary.tsv`, when `--counts` is provided
- `plot.map00941.flavonoid_biosynthesis.pdf/png`
- `plot.map00942.anthocyanin_biosynthesis.pdf/png`
- `plot.map00943.isoflavonoid_biosynthesis.pdf/png`
- `plot.map00944.flavone_flavonol_biosynthesis.pdf/png`
- `plot.all_pathways.combined.pdf/png`, when `--combined-figure` is used

If no expression matrix is provided, FlavoMine uses protein/family evidence only. If expression counts are provided, expression is transformed by `log10(count + 1)` by default and used as an auxiliary ranking term.

Rendering options include `--palette '#F7F7F7,#FDBE85,#B2182B'` for custom heat colors and `--highlight-genes GeneA,GeneB` for emphasizing study-focus candidates. Per-step display prioritizes higher `FlavoProtein_score` first and expression second.

No differential expression analysis is performed. High expression alone does not prove pathway function. Final candidates should be validated by phylogeny, domain or motif analysis, expression analysis, and biochemical or genetic experiments.

## Tests

Install `pytest` if it is not already available:

```bash
pip install -e ".[dev]"
```

```bash
pytest tests/
```

The smoke tests check CLI help commands and the lightweight `flavomine plot` examples. They do not download large models by default.

You can also manually smoke-test the plot module without running the protein model:

```bash
flavomine plot \
  --family-assignment examples/plot_example/flavomine_family_assignment.small.tsv \
  --counts examples/plot_example/expression_counts.small.tsv \
  --meta examples/plot_example/sample_metadata.small.tsv \
  --outdir examples/plot_example_out \
  --topn 2 \
  --show-topn 1 \
  --figure-format png \
  --combined-figure
```

## Citation

If you use FlavoMine, please cite:

```text
[manuscript in preparation]
```

BibTeX placeholder:

```bibtex
@misc{flavomine2026,
  title = {FlavoMine: protein-language-model-based prioritization of plant flavonoid enzyme candidates},
  author = {Liang, Yunlong},
  year = {2026},
  note = {Manuscript in preparation}
}
```

## License

FlavoMine is released under the MIT License. Before formal release, third-party code and dependency licenses should be audited for compatibility.

## Contact

Yunlong Liang

GitHub: [@simonliangyl123](https://github.com/simonliangyl123)

Email: simonliangyl123@gmail.com

## Roadmap

- FlavoMine-Protein stable release
- PyPI packaging
- conda-forge recipe
- documentation website
- FlavoMine-Omics module
- transcriptome-integrated candidate prioritization
