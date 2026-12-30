# Endometriosis microarray audit

Reproducibility candidate for *Auditing data leakage in endometriosis microarray classifiers: duplicate raw arrays and outcome-informed batch correction*. The models are used to study evaluation bias. They have no established clinical use.

## Check the reference tables offline

From this directory run the following with Python 3.9 or later. This verifies the source manifest, rebuilds pairs from the recorded hashes, and computes AUC, balanced accuracy, confusion counts and intervention summaries from supplied scores. It uses the standard library and does not train models.

    python3 -I -B verify.py

## Recompute from raw files

1. Use a POSIX system with a local file system that supports symbolic links. Allow at least 8 GB of free working storage in addition to the downloads. Install the dependencies below in dedicated environments.
2. Obtain the ten GEO files at the source URLs in `input_manifest.tsv`. Keep the original compressed bytes and exact filenames in a single directory with no symbolic links. The last row identifies the Fogg Lab probe annotation at a specific commit. Save it as `ann.tsv`. The manifest contains SHA-256 hashes. A changed upstream file needs separate review. Never replace the expected digest to force a match.
3. Use an empty directory outside this repository for the work files. Supply your actual paths. The pipeline makes no network requests. Repeating this command with the same work directory resumes checkpoints. To test a cold start, use a new empty directory.

```bash
python3 -I -B run.py \
  --geo /path/to/GEO \
  --annotation /path/to/ann.tsv \
  --rscript /path/to/R/bin/Rscript \
  --work /path/to/empty-work \
  --output /path/to/reports
```

A timestamped `endometriosis_replay_RESULT_*.zip` contains the audit. Start with `summary.json`, then `independent_check.txt`, both comparison tables and `interventions.tsv`. On an error, see the stage-specific error file. The raw files and expression matrices stay outside the report. After extraction you can independently check the score tables with `python3 -I -B verify.py /path/to/extracted-report`. That command verifies numerical tables, while the full driver also validates source files, fit convergence and ComBat multipliers.

### Software

The reference machine ran macOS 26.6 on arm64 with Python 3.9.6 and R 4.4.3. Use a virtual environment with `python3 -m pip install -r requirements.txt`. The five Python package versions are recorded in that file. The driver enforces NumPy 1.26.4 and scikit-learn 1.5.2. Install affy 1.84.0, hgu133plus2cdf 2.18.0, sva 3.54.0 and matrixStats 1.5.0 into the chosen R installation's own library. User and site libraries are isolated. The first three R package versions and R version are enforced. See `reference_session_R.txt` for the recorded dependency versions. Each run records its own versions. Cross-platform reproducibility remains to be tested.

## Evidence and interpretation

| Step | Inputs and code | Verification |
|---|---|---|
| Overlap | `geo_check.py`, five GEO RAW TAR archives, five series matrices checked for provenance | `samples.tsv` and `pairs.tsv` |
| Series-level processing | `rma.R`, `combat.R`, `panel.txt` | `expected_series.tsv`, `expected_scales.tsv`, `expected_cook.tsv` |
| Single-array processing | `single.R`, `mas_standard.R`, `mapping.tsv`, `fit.py` | `expected_mas.tsv`, four standard controls, eight isolation checks |
| Single-label interventions | `flip.R`, frozen training scalers and models from this run | `expected_interventions.tsv` |
| Summary statistics | `verify.py` | `expected_metrics.tsv` |

See [Methods and checks](METHODS.md) for denominators and tolerances. Reference scores are used for verification only. Scores relate to the same 37 test arrays across models. Computational agreement does not show independence, predictive validity or robustness to a different population.

The original software license is retained in LICENSE. GEO and third-party resources remain subject to their respective terms. The citation file refers to the associated preprint. This candidate contains GSM identifiers, analytic roles, derived labels and scores. No CEL files, raw clinical text, personal correspondence or expression matrices are bundled.
