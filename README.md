# Pooled CRISPR knockout screen analysis

Analysis of a pooled CRISPR knockout screen comparing treatment with control over time. The goal is to find genes whose knockout guides change in abundance differently from T0 to T12 under treatment.

The assignment uses the phrase *differentially expressed genes*. This dataset contains guide RNA counts, not gene RNA expression measurements. A positive result means **relative enrichment of guides targeting a gene** under treatment; a negative result means **relative depletion**.

## Data and question

- Ten sample lineages: five control and five treated, each measured at T0 and T12 (20 count columns).
- Approximately 40,000 guides targeting 10,000 genes, with four guides per gene.
- Primary contrast: `(treated T12 − treated T0) − (control T12 − control T0)` on the model's log abundance scale.

The input file is `CRISPR_dataset.txt`. It must have `guideNames` and `geneNames` columns, followed by integer guide counts named `t0_control_A` through `t0_control_E`, `t0_treat_A` through `t0_treat_E`, and the corresponding `t12_...` columns. Place it alongside the R Markdown file before rendering. The input count file is needed to reproduce the analysis.

## Analysis

The report is in `CRISPR_screen_analysis(2).Rmd`:

1. Validate the guide annotation, sample names, and raw counts. Filter guides using T0 counts only: at least 10 counts in at least three of the ten T0 libraries.
2. Calculate descriptive T0-to-T12 guide changes using TMM-adjusted log2 counts per million. These summaries check direction and guide agreement; they are not gene-level tests.
3. Run **MAGeCK-MLE** on retained *raw integer counts*. Its design includes separate T0/T12 lineage blocks, a common time effect, and `treat_extra`, the additional change under treatment. MAGeCK performs its own median normalization. Genes with `treat_extra` FDR below 0.05 form the primary hit list.
4. Use an **edgeR** quasi-likelihood model for a secondary guide-level screen. CAMERA provides a competitive guide-set comparison. Its FDR addresses a different null hypothesis from the MAGeCK-MLE gene-level test.
5. Compare hit lists and effect directions. The appendix contains the detailed zero-count analyses, NB/ZINB examples, discordant-guide checks, and sample ordination.

The T0 and T12 libraries with the same condition and letter are treated as a matched lineage. Control `A` and treated `A` are **not** assumed to be a matched pair. These assumptions should be checked against the experiment records.

## Requirements and running

- R with `rmarkdown`, `knitr`, and Bioconductor `edgeR`.
- MAGeCK available in a Conda environment inside Windows Subsystem for Linux (WSL).
- The current Rmd calls WSL distribution `Ubuntu`, user `tamim`, and `/home/tamim/miniconda3/bin/conda run -n mageckenv`. Edit the `mageck-run` chunk if your environment uses different names or paths.

From the directory containing the Rmd and input data, render the report in R:

```r
rmarkdown::render("CRISPR_screen_analysis(2).Rmd")
```

The report writes intermediate MAGeCK files to `mageck_mle/`, including the exported raw counts, design matrix, run log, and `primary.gene_summary.txt`. Rendering runs MAGeCK-MLE and its permutations, so it can take time. The input dataset and MAGeCK environment are required; the Rmd alone is not a self-contained analysis.

## Example findings

In the reported run, MAGeCK-MLE selected **19 genes at FDR < 0.05**: 14 with depleted guides and five with enriched guides under treatment. The descriptive guide changes agreed with the fitted direction for all four guides in 18 genes and for three of four guides in one gene. The edgeR/CAMERA screen produced a partly different candidate set. These are screen-level knockout-selection findings, not measurements of target-gene transcription.

The appendix explores substantial T12 guide dropout and illustrative NB/ZINB fits. Those exploratory models do not replace the primary MAGeCK-MLE analysis. Reported permutation p-values of zero reflect finite resolution, not a literal zero probability.

## Methods references

- Li W. et al. (2015). [Quality control, modeling, and visualization of CRISPR screens with MAGeCK-VISPR](https://doi.org/10.1186/s13059-015-0843-6). *Genome Biology*.
- Dai Z. et al. (2014). [edgeR: a versatile tool for the analysis of shRNA-seq and CRISPR-Cas9 genetic screens](https://pmc.ncbi.nlm.nih.gov/articles/PMC4023662/). *F1000Research*.
