# Time alignment of anti-amyloid ARIA reporting patterns

This repository accompanies the manuscript **“Time alignment of amyloid-related imaging abnormality reports with lecanemab and donanemab.”** It contains analysis code, aggregate derived result tables, publication tables, a statistical analysis plan, validation outputs, and code used to generate the publication figures.

## Scope

The study evaluates report-level coding and co-reporting patterns for lecanemab and donanemab in FAERS/AEMS, with JADER used for external contextualization. The analyses do not estimate treated-population incidence or risk, establish causal effects, or rank product safety.

## Repository contents

- `analysis_code/`: R scripts for the principal time-alignment and secondary analyses.
- `config/`: analysis constants, runtime configuration, and frozen snapshot hashes.
- `protocol/`: statistical analysis plan and data dictionary.
- `data/aggregate_results/`: aggregate derived tables underlying the reported numerical results.
- `data/publication_tables/`: main and supplementary publication tables.
- `figure_code/`: repository-portable code for all publication-figure candidates and selected figures.
- `environment/`: R dependency and environment records.
- `MANIFEST_SHA256.csv`: file-level size and SHA-256 manifest generated for the tagged release.

## Source data

FAERS/AEMS quarterly files are available from the US Food and Drug Administration. JADER files are available from the Pharmaceuticals and Medical Devices Agency. Raw individual safety reports, case-level analytic datasets, and the clinical terminology review dictionary are not included in this repository.

## Reproducing the publication figures

The included aggregate tables are sufficient to regenerate the publication-figure candidates and the selected main figures:

```r
Rscript figure_code/12_build_CNSNT_figures.R
```

The script infers the repository root from its own path and writes figures to `figures/` and palette checks to `qa/`.

To verify the release file manifest:

```text
python tools/verify_manifest.py
```

## Reproducing the full analysis

The full report-level analysis additionally requires locally obtained FAERS/AEMS and JADER source releases and the frozen clinical review inputs. Paths are supplied through environment variables; no computer-specific absolute source-data path is stored in the public repository. Package versions are recorded in `environment/renv.lock`.

## Data and code citation

Repository: <https://github.com/datiancaihaha/faers-anti-amyloid-aria-reporting-patterns>

Release: <https://github.com/datiancaihaha/faers-anti-amyloid-aria-reporting-patterns/releases/tag/v1.0.0>

Please cite the associated article and the versioned repository release.

## Contact

Feichi Chen  
Department of Geriatrics, The First Affiliated Hospital of Wenzhou Medical University  
Wenzhou 325000, Zhejiang, China  
Email: chenfeichi@wmu.edu.cn
