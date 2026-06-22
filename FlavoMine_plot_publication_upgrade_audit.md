# FlavoMine Plot Publication Upgrade Audit

Audit date: 2026-05-29

## Scope

The existing `flavomine plot` command was upgraded to generate cleaner publication-oriented schematic pathway figures for:

- `map00941`: flavonoid biosynthesis
- `map00942`: anthocyanin biosynthesis
- `map00943`: isoflavonoid biosynthesis
- `map00944`: flavone and flavonol biosynthesis

The module remains a candidate prioritization and visualization tool. It does not perform differential expression analysis and does not validate enzyme function.

## Files Modified

- `flavomine/plot_render.py`
- `flavomine/plot_score.py`
- `flavomine/plot.py`
- `flavomine/cli.py`
- `README.md`
- `docs/plot_module.md`

## Implemented Improvements

### Figure Quality

- Uses matplotlib with sans-serif font preferences: Arial, Helvetica, DejaVu Sans.
- Exports high-resolution PNG and vector PDF.
- Enlarged pathway spacing and reaction/candidate nodes to reduce overlap.
- Uses expression heat coloring for candidate gene boxes when an expression matrix is supplied.
- Adds heat colorbar labelled according to the selected transform.
- Adds reaction-arrow and confidence-border legend.
- Uses thicker reaction arrows when a confident top candidate is assigned to that step.

### Candidate Labels

- Displays top `--show-topn` genes per metabolic step.
- Supports multiple genes inside a candidate box on separate lines.
- Truncates long IDs only in the figure, while preserving full IDs in tables.
- Keeps `no candidate` boxes for empty steps.

### Input Handling

- Keeps `--counts`.
- Adds aliases:
  - `--expression`
  - `--fpkm`
- All three map to the same expression matrix input.
- Runs without expression matrix using protein/family evidence only.

### Ranking Logic

Per-step representative selection now prioritizes:

1. `FlavoProtein_score`
2. expression value, when available
3. branch compatibility and combined plotting score

Tables still report:

- `FlavoProtein_score`
- `FlavoPlot_final_score`
- `BranchMatchScore`
- `PlotRankScore`
- expression columns
- confidence columns

### Optional Rendering Enhancements

Added CLI options:

```bash
--palette "#F7F7F7,#FDBE85,#B2182B"
--highlight-genes GeneA,GeneB
--combined-figure
```

`--highlight-genes` draws a gold border around matching gene/query IDs.

`--combined-figure` creates:

```text
plot.all_pathways.combined.png
plot.all_pathways.combined.pdf
```

## Validation Commands

Help command:

```bash
flavomine plot -h
```

Status: passed.

No-expression example:

```bash
flavomine plot \
  --family-assignment examples/plot_example/flavomine_family_assignment.small.tsv \
  --outdir examples/plot_example_out_pub_no_counts \
  --topn 2 \
  --show-topn 2 \
  --figure-format png,pdf \
  --combined-figure
```

Status: passed.

Expression example:

```bash
flavomine plot \
  --family-assignment examples/plot_example/flavomine_family_assignment.small.tsv \
  --expression examples/plot_example/expression_counts.small.tsv \
  --meta examples/plot_example/sample_metadata.small.tsv \
  --outdir examples/plot_example_out_pub_counts \
  --topn 2 \
  --show-topn 2 \
  --figure-format png,pdf \
  --highlight-genes GeneUGT,GeneFLS \
  --combined-figure
```

Status: passed.

## Output Files

The expression example generated:

- `flavomine_plot_ranked_candidates.tsv`
- `flavomine_plot_pathway_step_candidates.tsv`
- `flavomine_plot_top_pathway_genes.tsv`
- `flavomine_plot_pathway_summary.tsv`
- `flavomine_plot_expression_summary.tsv`
- `flavomine_plot_log.txt`
- `plot.map00941.flavonoid_biosynthesis.png/pdf`
- `plot.map00942.anthocyanin_biosynthesis.png/pdf`
- `plot.map00943.isoflavonoid_biosynthesis.png/pdf`
- `plot.map00944.flavone_flavonol_biosynthesis.png/pdf`
- `plot.all_pathways.combined.png/pdf`

## Visual Check

`plot.map00942.anthocyanin_biosynthesis.png` was opened locally and confirmed to be nonblank. It includes:

- pathway title
- metabolite boxes
- enzyme reaction boxes
- candidate gene boxes
- expression heat coloring
- expression colorbar
- reaction arrow legend
- confidence border legend
- highlighted candidate border for selected genes

## Test Status

Initial direct example commands passed. After adding the `dev` optional dependency and installing with `pip install -e ".[dev]"`, the smoke test suite also passed:

```text
7 passed
```

## Known Limitations

- The pathway diagrams are simplified original schematics, not KEGG image reproductions.
- Very dense real datasets may still need manual `--show-topn 1` or pathway-specific plotting for best readability.
- Metabolite labels are truncated in figures to avoid overlap; full candidate IDs and scores are preserved in TSV outputs.
- Edge width represents top-candidate confidence/priority, not measured metabolic flux.

## Future Improvements

- User-supplied custom pathway templates.
- Interactive HTML pathway output.
- Optional metabolite abundance coloring.
- Optional DESeq2 result overlay.
- Per-sample or per-stage mini-heatmaps inside candidate nodes.

## Final GitHub Sync Check, 2026-06-22

Commands run successfully:

```bash
python -m pip install -e .
flavomine -h
flavomine protein -h
flavomine assign-family -h
flavomine plot -h
flavomine plot \
  --family-assignment examples/plot_example/flavomine_family_assignment.small.tsv \
  --outdir examples/plot_check_no_counts \
  --topn 2 \
  --show-topn 1 \
  --figure-format png \
  --combined-figure
flavomine plot \
  --family-assignment examples/plot_example/flavomine_family_assignment.small.tsv \
  --counts examples/plot_example/expression_counts.small.tsv \
  --meta examples/plot_example/sample_metadata.small.tsv \
  --outdir examples/plot_check_counts \
  --topn 2 \
  --show-topn 1 \
  --figure-format png \
  --combined-figure \
  --highlight-genes GeneUGT
```

Both plot runs generated the expected ranked tables, pathway summary tables and map00941-map00944 PNG figures. Temporary check output directories were removed after verification.

The project exposes a `dev` extra in `pyproject.toml`, so tests can be run after:

```bash
pip install -e ".[dev]"
pytest tests/
```

Final test status after installing the `dev` extra:

```text
7 passed
```

README updates completed:

- Replaced the placeholder GitHub clone URL with `https://github.com/simonliangyl123/FlavoMine.git`.
- Clarified that PyPI and conda-forge installation are planned but not available until formal release.
- Added `flavomine plot` status notes, including that it does not run ESM2, LightGBM, DIAMOND or differential-expression analysis.
- Updated test instructions to use the `.[dev]` optional dependency.

GitHub sync note:

- `.gitignore` now keeps generated outputs ignored via `examples/*_out*/` and `examples/plot_check*/`.
- The default DIAMOND family reference database is explicitly unignored with `!models/family_reference/flavomine_positive_family_reference.dmnd`, so `assign-family` can work from a cloned repository if the model/reference files are committed.
