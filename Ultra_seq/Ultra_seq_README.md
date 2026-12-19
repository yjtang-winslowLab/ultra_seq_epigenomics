# Ultra-Seq Analysis Pipeline

**Ultra-Seq: Massively Parallel Quantification of Growth Phenotype by Sequencing**

Created by **Yuning J. Tang**  
Dept of Genetics, Stanford University

---

## Overview

Tuba-seqUltra (a.k.a Ultra-Seq) analyzes growth phenotypes with gene perturbation from barcode sequencing data. The pipeline processes sample count files, calculates cell numbers with spike-in normalization, bootstraps tumor metrics, and performs statistical analysis to produce robust gene- and guide-level results.

---

## Pipeline Structure
Step 1: Data Merge      ──> Step 2: Spike-in Normalization ──> Step 3: Nested Dictionary  
       │                                      │
       └─────────────────┐                    │
                         │                    │
         Step 4: Tumor Bootstrap Metrics  ──>  Step 5: Serial Bootstrap      
                                              │
                                         Step 6: Stats, CIs, p-values, FDR, Meta Analysis

---

## Usage

Install the R packages \`tidyverse\` and \`furrr\`. From the repository's
\`Ultra_seq/\` directory, run these commands in a single R session so each
step can use the objects created by the preceding steps:

\`\`\`r
source("step1_master_df.R")
source("step2_cellnum.R")
source("step3_df_to_dt.R")
source("step4_bootstrap_and_calculations.R")
source("step5_callmetrics_parallel.R")
source("step6_hypothesis_testing.R")
\`\`\`

The scripts use the bundled \`pilot_data/\` and \`expt_info.csv\` by default.
Use \`step5_callmetrics_loop.R\` in place of the parallel script to run
sequentially. The parallel script uses a forked plan on Linux and macOS.
Use \`plan(multisession, workers = 4)\` in that script on Windows.

The defaults of 10 bootstrap draws and seed 1 are for a quick pilot run.
Set \`ULTRA_SEQ_BOOTSTRAPS\` to an iteration count appropriate for the desired
tail-probability resolution and \`ULTRA_SEQ_SEED\` to reproduce a run with the
same implementation. For example, set
\`Sys.setenv(ULTRA_SEQ_BOOTSTRAPS = "1000", ULTRA_SEQ_SEED = "42")\` before Step 5.
Step 6 adds half a draw to each tail so the gene-level Z-scores are finite.
With 10 valid draws, the smallest possible two-sided guide p-value is 1/11.

Steps 1–3 save intermediate files under \`output/\`. Step 5 writes a bootstrap
RDS file in the working directory, and Step 6 writes guide and gene tables
under \`output/tables/point_est/KTC/\`.

---

## Citation

If you use this pipeline, please cite: Tang YJ et al.
