# FlavoMine Plot Module

## Overview

`flavomine plot` prioritizes pathway-step candidates from `flavomine_family_assignment.tsv` and renders original schematic figures for four flavonoid-related pathway groups:

- `map00941`: Flavonoid biosynthesis
- `map00942`: Anthocyanin biosynthesis
- `map00943`: Isoflavonoid biosynthesis
- `map00944`: Flavone and flavonol biosynthesis

This module supports candidate prioritization and visualization. It does not perform functional validation and does not claim confirmed enzyme activity.

## Inputs

Required:

```bash
--family-assignment flavomine_family_assignment.tsv
--outdir FlavoMine_plot_out
```

Optional:

```bash
--counts all.counts.tsv
--expression all.expression.tsv
--fpkm all.fpkm.tsv
--meta sample_metadata.tsv
```

The family-assignment table should include `query_id`, `FlavoProtein_score`, `predicted_enzyme_family`, `predicted_pathway_branch`, and `family_assignment_confidence`. Reference similarity columns such as `best_pident`, `best_qcov`, and `best_scov` are used when available.

The counts table may be a simple matrix with a first gene ID column or a featureCounts-style table with `Geneid`, `Chr`, `Start`, `End`, `Strand`, and `Length`.

## Scoring Formula

Protein/family-only score:

```text
ProteinOnlyScore =
  0.55 * FlavoProteinScore +
  0.15 * ConfidenceScore +
  0.10 * PidentScore +
  0.10 * QcovScore +
  0.10 * ScovScore
```

Combined score, when expression counts are supplied:

```text
CombinedScore =
  0.45 * FlavoProteinScore +
  0.10 * ConfidenceScore +
  0.10 * PidentScore +
  0.10 * QcovScore +
  0.10 * ScovScore +
  0.15 * ExpressionScore
```

Per-step plotting rank:

```text
PlotRankScore = 0.90 * FlavoPlot_final_score + 0.10 * BranchMatchScore
```

Expression is auxiliary evidence and should not dominate candidate interpretation.

For the gene displayed at each metabolic step, FlavoMine sorts candidates by `FlavoProtein_score` first, expression value second, and branch compatibility after that. This keeps the figure aligned with the protein/family evidence while still showing expression-supported candidates preferentially when scores are close.

## Expression Handling

By default, `flavomine plot` uses mean counts and transforms expression as:

```text
log10(mean count + 1)
```

Supported transforms:

- `raw`
- `log10`
- `log2`

Supported summaries:

- `mean`
- `max`
- `median`

Expression scores are robust-scaled among retained candidate genes using the 5th and 95th percentiles. No differential expression analysis is performed.

## Pathway Templates

Built-in templates are defined in `flavomine/pathway_templates.py`. They are simplified original pathway diagrams and do not use KEGG images.

The templates include common families such as `CHS`, `CHI`, `F3H`, `F3H_CYP75B`, `F3_5_H_CYP75A`, `DFR`, `ANS`, `ANR`, `LAR`, `FLS`, `FNS`, `FNS_CYP93B`, `UGT`, `OMT`, `ACYLTRANSFERASE`, `PAL`, `C4H_CYP73A`, `4CL`, `CHR`, `IFR`, `IFS`, and `CYP81E`.

## Outputs

Main tables:

- `flavomine_plot_ranked_candidates.tsv`
- `flavomine_plot_pathway_step_candidates.tsv`
- `flavomine_plot_top_pathway_genes.tsv`
- `flavomine_plot_pathway_summary.tsv`
- `flavomine_plot_expression_summary.tsv`, when counts are provided
- `flavomine_plot_log.txt`

Figures:

- `plot.map00941.flavonoid_biosynthesis.pdf/png`
- `plot.map00942.anthocyanin_biosynthesis.pdf/png`
- `plot.map00943.isoflavonoid_biosynthesis.pdf/png`
- `plot.map00944.flavone_flavonol_biosynthesis.pdf/png`
- `plot.all_pathways.combined.pdf/png`, when `--combined-figure` is used

## Rendering Options

The plotting backend uses matplotlib and exports vector PDF plus high-resolution PNG. Figures use a white background, sans-serif fonts, rounded metabolite and enzyme nodes, clear reaction arrows, confidence borders, and an expression heat colorbar when expression data are supplied.

Useful options:

```bash
--figure-format pdf,png
--dpi 300
--palette "#F7F7F7,#FDBE85,#B2182B"
--highlight-genes RUN14231.t1,Lr08g002945
--combined-figure
```

`--palette` accepts comma-separated colors from low to high expression. `--highlight-genes` draws a gold border around matching query IDs or gene IDs. `--combined-figure` creates a 2x2 summary across the selected pathway maps.

## Interpretation Limits

Use terms such as:

- high-confidence candidate
- pathway-step candidate
- expression-supported candidate
- protein/family-supported candidate

Avoid terms such as:

- confirmed enzyme
- true UFGT
- validated pathway gene
- proves function

UGT family assignment does not prove UFGT activity. Use `UFGT-like candidate` only when the candidate is assigned to an anthocyanin branch and still requires validation.

## Example Commands

Without expression:

```bash
flavomine plot \
  --family-assignment examples/plot_example/flavomine_family_assignment.small.tsv \
  --outdir examples/plot_example_out_no_counts \
  --topn 2 \
  --show-topn 1
```

With expression:

```bash
flavomine plot \
  --family-assignment examples/plot_example/flavomine_family_assignment.small.tsv \
  --expression examples/plot_example/expression_counts.small.tsv \
  --meta examples/plot_example/sample_metadata.small.tsv \
  --outdir examples/plot_example_out_counts \
  --topn 2 \
  --show-topn 2 \
  --combined-figure \
  --highlight-genes GeneUGT
```

## Future Roadmap

Future extensions may include:

- `--de-results` for DESeq2 differential expression integration
- `--metabolite` for metabolite abundance matrices
- `--anchor-genes` for coexpression with marker genes
- `--custom-template` for user-defined pathway templates
- `--html` for interactive pathway output
