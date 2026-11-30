# Filter human genes

## Introduction

Fit a quadratic trendline to human MANE Select transcript GC content and
predicted −MFE. Highlight GABARAP and select transcripts on or above a parallel
curve passing through it.

## Data

Copy the input from the repository root:

```sh
mkdir -p work/2026/1130.filter_human_genes
cp results/human/05_mane_start_codon_structure.tsv work/2026/1130.filter_human_genes/00_mane_start_codon_structure.tsv
```

## Commands

Activate the project scripts environment from the repository root:

```sh
mamba activate start-ss-scripts
```

### Step 1. Plot and filter transcripts

Fit the trendline using all valid input rows, then save the plot and a TSV
containing the original columns for selected rows, including GABARAP.

```sh
python work/2026/1130.filter_human_genes/01_filter_human_genes.py work/2026/1130.filter_human_genes/00_mane_start_codon_structure.tsv
```

The outputs are `01_gc_vs_mfe_gabarap_threshold.png` and
`01_genes_on_or_above_gabarap_threshold.tsv` in this directory. Use
`--plot-output` or `--filtered-output` to choose different paths.

### Step 2. Compute Gamma-based normal scores

Fit a zero-location Gamma distribution to positive −MFE values within each GC
group. The output preserves every input row and column, then appends the fitted
shape and scale and the Gamma-based normal score. Groups with fewer than 10
positive values or failed fits receive `NaN` for all three appended columns.
Invalid GC rows receive `NaN` throughout; rows with invalid or negative −MFE
retain `NaN` scores. Zero −MFE is evaluated at the fitted CDF at zero. CDF
probabilities are clipped to `[1e-12, 1 − 1e-12]` before the inverse normal
transformation.

```sh
python work/2026/1130.filter_human_genes/01_compute_zscore.py work/2026/1130.filter_human_genes/00_mane_start_codon_structure.tsv
```

The output is `01_mane_start_codon_structure.tsv` beside the input. SciPy is
included in `scripts-env.yml` for Gamma fitting, CDF evaluation, and the inverse
normal CDF.
