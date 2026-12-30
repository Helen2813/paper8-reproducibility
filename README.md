# Endometriosis microarray classifier audit · v2.0.0

Auditing data leakage in endometriosis microarray classifiers: duplicate raw arrays and outcome-informed batch correction

**Study authors** Elena Krikun and Abedalrhman Alkhateeb. [Earlier preprint](https://doi.org/10.64898/2026.11.15.26368137). The original code-only snapshot is retained at [ee01533](https://github.com/Helen2813/paper8-reproducibility/tree/ee01533b10bef3d9bbb1fd792eb34efea9fa12d1). This release contains the revision analyses and derives from the R02 research package.

## Start here

- [48 matched pairs with digests](data/literature/01_crosswalk_48.tsv)
- [Inventory of 254 arrays](data/data/metadata_254.tsv)
- [34 groups of matching scans](data/data/groups_34.tsv)
- [Raw-file workflow](code/README.md) and [analysis notes](code/METHODS.md)
- [Supplementary data guide](data/README.txt)

From the unpacked root run the following offline check with Python 3.9 or later. It uses only the standard library and recomputes metrics from the bundled scores. Work outside the distribution for any generated raw inputs. Never add local research inputs or generated participant-level files to a public commit.

```bash
python3 -I -B verify_release.py
```

## Interpreting the crosswalk

The file data/literature/01_crosswalk_48.tsv links pairs by GEO identifier, with hashes for decompressed CEL files, coordinate-ordered signal vectors and DAT fields. The companion data/data/metadata_254.tsv contains the five-series inventory. See data/data/groups_34.tsv for test-array groups. The 48 pairs comprise 41 across the Cook split and seven within training. These are measurement matches. They do not authenticate participant identity. The full supplementary table guide is data/README.txt. The exact same data/ contents are supplied separately as supplementary data.

## Verification by analysis

| Analysis | Inputs | Command or instructions | Expected result |
|---|---|---|---|
| Raw overlap and Cook reconstructions | Ten GEO downloads and the pinned mapping in code/input_manifest.tsv | Follow code/README.md in its own environment | 48 pairs, 54 fits, 1,998 test scores |
| Offline Cook checks | Bundled reference scores | From code/ run python3 -I -B verify.py | 5,476 intervention comparisons and the counts above |
| Deposited forest, Table S19 and Note 11 | add/votes.tsv, add/external.tsv | From add/ run python3 -B check_scores.py | On 148 arrays, AUC 0.610, 0.630, 0.641 and 0.590 for training sizes 59, 33, 32 and 30 |
| Date comparisons, Table 2, Notes 2–3 | add/sample.tsv, add/lodo_pred.tsv, add/perm.tsv | Same command | 65 grouped checks across date and forest results without an optional R run. ENDO versus NUPP AUC 0.893 and date-only AUC 0.935 |
| Primary 193-gene benchmark | User-generated intensity.tsv | From add/ run python3 -B primary.py | Agreement to 1e-7 for five sample split seeds and the held-out-date estimates |
| Additional deposited forest fits | Three original GEO series matrices | Follow the R instructions below | Compare generated votes with the archived scores by GSM, seed and training set |
| Historical training-label perturbations | Aggregates in data/supplementary_data and data/checks | Tables S4–S6, Note 8 | 1,194 paired differences. The full historical fitting sequence remains unavailable |

Use a fresh unpacked copy for a rerun. Verify SHA256SUMS before generating new files. No download is made by the offline tests. Do not run Python with -O. The raw workflow in code/ is the unchanged RC01 implementation, including its own dependencies, checksums and license. Keep the add/ environment separate. For add/ the tested versions are Python 3.12.16, NumPy 2.3.5, pandas 2.2.3, SciPy 1.17.0 and scikit-learn 1.8.0. Limit BLAS threads to one for small refits if desired. Running check_scores.py or primary.py verifies stored predictions first. The interval routines hold scores fixed. The synchronized permutation maxima are recomputed from saved panel results.

For primary.py use the 148 individual GSE51981 CEL files. Process each array separately by MAS5 at target intensity 500. Write a tab-separated table to add/intensity.tsv with first column gsm and the unlogged positive intensities in the exact probe order in add/probes324.txt. The script applies log2 inside the analysis. The expression matrix is not redistributed. We tested the refit with the archived MAS5 matrix. The 270 and 990 panels are checked from scores only.

## Optional R reconstruction

Obtain GSE25628, GSE6364 and GSE51981 series_matrix.txt.gz files from code/input_manifest.tsv and verify their hashes. Use the complete accession-prefixed filenames. From a working copy of add/ run

    Rscript --vanilla deposited.R /absolute/path/to/GEO
    python3 -B check_scores.py

The archived fits used R 4.5.0, sva 3.54.0, limma 3.62.2 and randomForest 4.7-1.2. The R script writes local expression summaries, designs, predictions and session information. Keep generated expression files local. The check compares the four no-tissue-omission runs with saved votes across five seeds. The optional script extends the earlier tissue sensitivity script to the two precautionary exclusions. The extended R script has not been rerun from GEO in this release check. Numerical versions and builds can affect predictions. Investigate any mismatch before interpreting new results.

The training-only deposited-matrix forest differs from the single-array MAS5 forest. In data/forest/mas5_builds.csv, fast labels the archive-matched criterion build, off the contraction-disabled control and here the Python 3.12.16 / scikit-learn 1.8.0 control rerun. The final column uses a diagnostic threshold of 0.5. For the 59-array model at seed 1234567 the full-test AUC was 0.754527 versus 0.754436. See Note 4.

## Data scope

The distribution contains public identifiers, sample roles, derived analytic labels, array acquisition dates and scores. No CEL archives, raw expression matrices, reviewer reports or private correspondence are included. GEO and third-party resources retain their applicable terms. No clinical use is intended. Preprint and code citations in code/ identify prior work. They are not a DOI for this revision.


## Citation and scope of the license

Use the root CITATION.cff for the release software. The earlier preprint DOI identifies the study separately. The nested code/CITATION.cff is the preserved RC01 metadata. The [MIT license](LICENSE) applies to original software and documentation owned by the author. It does not relicense GEO data, upstream annotations or other third-party content. Consult [GEO policies](https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html), the individual records and upstream terms. Use the accession links to cite source studies. Do not attempt to identify participants. This resource does not establish patient-level independence or diagnostic validity.

## Version 2.0.0 checks

The extra training exclusions in add/deposited.R are applied once each. Comparisons with optional rerun votes now require matching accession, training-set and seed keys. The primary-panel input must contain positive finite values for the expected records. These checks do not alter the archived estimates. The raw R workflow and the archived predictions have different verification levels as described above.
