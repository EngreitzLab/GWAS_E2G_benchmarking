# Comparing new models in the GWAS workflow

## Redraw the GWAS panels

Use the original results root as ARCHIVE and the extracted Supplementary
Table 7 workbook from the [ENCODE paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC13471189/)
as TABLE7. Keep local results under runs/. Run the extraction on Sherlock
within an allocation. For reference figures alone omit the overlay line.

```bash
mkdir -p runs
pixi run --frozen -e workflow python figure_data.py --archive "$ARCHIVE" \
  --overlay matched runs/release01/results AG2_release \
  --table7 "$TABLE7" > runs/plot-records.tsv
pixi run --frozen -e workflow Rscript plot_gwas.R runs/figures01 runs/plot-records.tsv
```

Add one --overlay per new model. Retain scE2G_multiome in each new run.
The plot extractor checks that all three reference points reproduce and
the added method covers the same aggregate denominators. Inspect the
underlying sample mapping separately. In particular, the two CD14 samples
reuse one AG2 condition. They enter per-sample linking twice under the
archived weighting and do not represent independent evidence.

The output includes vector PDF, 320 dpi PNG and source.tsv. In that table
x is recall, y is enrichment or precision, and l/h suffixes give interval
limits. The n column counts variant or credible-set observations in the
corresponding aggregate. In the ENCODE linking panel it counts biosamples.
The matched, coarse, single and lines figures use the archived combined
curves with their own suggested-threshold points and the linking tables
with and without PoPS. The standalone overlap table is retained for audit.
Its matched total can differ from the curve total, so do not substitute its
points on the curves. Archived methods have different biosample coverage.
The ENCODE panels use the published values for Fig. 2f and 2g directly.
The scE2G cell-line comparison has different definitions and cannot extend
the 473-biosample ENCODE linking benchmark.

The combined cell-line figure adds the methods from the single-cell run to
the bulk comparison. It checks shared operating points and interval estimates
before combining, then keeps the bulk comparison's threshold grid for each
shared method. This figure is an extension of the archived panels.

## Setup

Based on EngreitzLab/GWAS_E2G_benchmarking at 79e1c2a (Maya’s offboarding branch).
Run from this directory. Keep model outputs and generated configs private.
Use Linux for scoring and a SLURM allocation on Sherlock.

## Choose a panel

- `pixi run python prepare_models.py blood` prints the 23 sample IDs required by
  `config/mine/config_comparisons_hd_blood.tsv` and `config_hd_pred.yml`.
  T, B and NK groups each pair with lymphocyte and total white counts.
  Monocytes pair with monocyte and total white counts. Erythroid cells pair
  with RBC, MCH, MCHC, MCV, Hb, HbA1c, Ht and Plt.
  The NK group includes ILC and the B group includes plasma cells.
  The archived comparison omits dendritic cells and progenitors. The ALL
  heatmap here covers only the selected samples. The [paper](https://doi.org/10.1038/s41588-026-02695-8)
  reports 28 cell types. The fine_grained rows in [Table S5](https://pmc-oa-opendata.s3.amazonaws.com/PMC13447104.1/41588_2026_2695_MOESM3_ESM.xlsx)
  specify 23 distinct clusters. Expanding the archived groups gives all 64
  cluster–trait pairs for overlap. Restricting to traits with known genes
  removes WBC and Ht and matches all 41 linking pairs. The cause of the
  difference from 28 remains unclear.
- `pixi run python prepare_models.py lines` uses the separate sc_bulk config.
  It pairs K562 with RBC, MCV and HbA1c and GM12878 with Lym and AID_Combined.
  Linking uses the combined lines and 11 of 14 blood traits with known genes.
  The original ENCODE
  atlas-wide top-ten selection is a separate analysis.

## Baseline regression

Use a fresh checkout with a dedicated scratch directory. Run inside SLURM
with the thread limits below. Set ARCHIVE to the original results directory.
The checker compares counts, recall, enrichment and linking precision with
and without PoPS. It ignores adjusted P values that depend on the model set.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
pixi run --frozen -e workflow python -m unittest test_prepare_models test_ag2_links
pixi run --frozen -e workflow python smoke.py
pixi run --frozen python prepare_models.py lines --run lines01 --scratch "$SCRATCH" \
  --baseline scE2G_multiome --baseline DNase_ENCODE_rE2G
pixi run --frozen -e workflow snakemake all --cores 2 --dry-run --configfile runs/lines01/config.yml
pixi run --frozen -e workflow snakemake all --cores 2 --configfile runs/lines01/config.yml
pixi run --frozen python validate_baselines.py lines \
  "$ARCHIVE/2025_0323_scE2G_versus_bulk" runs/lines01/results
```

## AG2 consensus release

The released e2g_links.parquet contains only passing links. Use the release
as a fixed operating point. A cutoff of zero retains all released links.
The workflow also generates curves internally. Exclude those AG2 curves
from full-range comparisons because missing links have unknown scores.

```bash
pixi run --frozen -e workflow python ag2_links.py "$AG2_PARQUET" "$AG2_DIR"
pixi run --frozen python prepare_models.py blood --run release01 --scratch "$SCRATCH" \
  --baseline scE2G_multiome --model AG2_release gradient_score 0 "$AG2_DIR"
pixi run --frozen -e workflow snakemake all --cores 2 --dry-run --configfile runs/release01/config.yml
# After reviewing the DAG, repeat without --dry-run, then compare the baseline.
pixi run --frozen python validate_baselines.py blood "$ARCHIVE/2025_0323_hd_pred" runs/release01/results
```

Set AG2_DIR to a fresh path. Review mapping.tsv before scoring. The proposed
22 conditions cover 23 sample IDs. Both PBMC CD14 clusters reuse the same
blood condition. Additional proxies are activated marrow CD8 for unsplit CD8,
orthochromatic erythroblast for normoblast and central memory CD4 for PBMC
memory CD4. These are ontology matches, with no assumption of identical donors
or cell states. No cell-line matches were found in this release index.

Use the supplied Gaussian-smoothed absolute expression gradient directly.
Keep the maximum per condition, hg38 half-open interval and gene symbol.
Keep proximal links for upstream processing. The archived linking rule ranks
genes by maximum score. Do not sum duplicated conditions or multiply by ATAC.
For full-range evaluation obtain unfiltered scores on the shared candidate
universe and document the readout and calibration separately.

## Unthresholded inputs and run

Supply one unthresholded hg38 TSV.gz per ID named ID.tsv.gz. Use chr, start,
end (BED coordinates), TargetGene (HGNC symbol) and a finite numeric score
where higher means stronger evidence. Score the full candidate universe,
including background SNP regions. Match candidate intervals and gene
coverage across models when comparing scoring ability. Keep track IDs,
target expression readout, attribution aggregation and sign policy with the
run. Label proxy tracks explicitly. A variant effect or raw per-base gradient
alone does not provide these pair scores.

Set AG2_DIR and MODEL_DIR to the respective directories and AG2_CUTOFF and
MODEL_CUTOFF to independently calibrated operating points. Replace Score
with each actual column. Avoid whitespace and shell metacharacters in paths
because upstream rules interpolate paths unquoted.

```bash
pixi run python -m unittest test_prepare_models
pixi run -e workflow python smoke.py
pixi run python prepare_models.py blood --run blood01 --scratch "$SCRATCH" \
  --baseline scE2G_multiome --march-atac --baseline scE2G_ATAC --baseline scABC \
  --model AG2 Score "$AG2_CUTOFF" "$AG2_DIR" \
  --model Candidate Score "$MODEL_CUTOFF" "$MODEL_DIR"
pixi run -e workflow snakemake all --cores 1 --dry-run --configfile runs/blood01/config.yml
```

The example explicitly selects March 18 scATAC files for scABC and scE2G_ATAC.
The original February paths were missing on Oak. Equivalence is unverified.
For lines add `--baseline DNase_ENCODE_rE2G` and choose a new run name.
Use `--background` for a relocated 1000G BED. Preparation checks headers and
the first score only. Smoke configs reference temporary files and are disposable.
After checking the DAG, run the same Snakemake command without --dry-run
inside a suitable allocation. Pin OMP_NUM_THREADS, OPENBLAS_NUM_THREADS
and MKL_NUM_THREADS to 1. The workflow environment supplies R and CLI
dependencies directly. Results go under runs/blood01/results, including
enrichment–recall curves and thresholded linking precision/recall with
and without PoPS. The upstream heatmaps also process the full variant key.
Use the matched comparison for the 11-trait analysis.
