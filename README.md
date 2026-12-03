# CABANA-symptom-outcomes

Analysis code for the CABANA secondary analysis:

**Patient-Reported Symptoms and Subsequent Clinical Outcomes in Atrial Fibrillation Adjusted for Spot-ECG Rhythm: A CABANA Secondary Analysis**

This repository contains analysis scripts, statistical analysis plans, and non-identifiable aggregate result files. It does **not** contain CABANA participant-level data and must not be used to redistribute them.

## Data availability (participant-level data)

CABANA participant-level data are available from the NHLBI Biologic Specimen and Data Repository Information Coordinating Center (BioLINCC; accession [HLB02762323a](https://biolincc.nhlbi.nih.gov/studies/cabana/)) on application, subject to institutional approval and a Research Materials Distribution Agreement (RMDA). The authors cannot redistribute participant-level data. Do not add BioLINCC extracts, SAS datasets, `.RData` files, or any individual-level outputs to this repository.

The manuscript analysis used the research-materials release of 28 July 2023.

## How the scripts expect local data

Scripts load de-identified SAS files (`arh`, `assessfu`, `rand`, `ecg`, `status`, `death`, `hosp`, `brreport`, `mdh`, and related CRFs) with the R package `haven`. The current path in `analysis/manuscript_v5/prepare_v5.R` is:

```r
root <- file.path(Sys.getenv("HOME"), "Downloads/CABANA_2023a/data/SAS")
```

Edit `root` (or create that directory layout) after you have obtained the BioLINCC release under your own RMDA. `analysis/sensitivity_v8.R` currently calls `setwd()` to a local project folder that contained `manuscript_v5/prepare_v5.R`; after cloning, set the working directory so that this relative path resolves, or edit that line.

Scripts are written not to print or export raw participant rows. Published outputs in `results/` are aggregate summaries (sample sizes, event counts, hazard ratios, and table cells).

## Repository layout

- `analysis/manuscript_v5/` — data preparation, primary current-score landmark analysis, selection tables, and figures
- `analysis/manuscript_v6/` — reviewer-driven sensitivity analyses and nested models
- `analysis/manuscript_v7/` — additional audit and confounder/burden checks
- `analysis/sensitivity_v8.R` — V8 addendum: relaxing the baseline MAFSI eligibility requirement and contact-only censoring (the estimates reported in the current manuscript)
- `analysis/reproducibility_v3/` — independent reproduction scripts and software versions
- `docs/` — statistical analysis plans
- `results/` — aggregate CSV files and logs corresponding to the reported analyses

## Software

See `analysis/reproducibility_v3/software_versions.txt`.

## License

MIT License (same license used in the author's [NOAF-DM-ICU](https://github.com/shiyongfeng-R/NOAF-DM-ICU) repository).
