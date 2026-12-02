# Spectral validation checkpoint (Phase 2.1)

This offline diagnostic tool evaluates the existing `wooster-greedy-cosine-v1` implementation. It does not modify production preprocessing, scoring, graph construction, API, or interface. Run from the repository root (Python 3.11+). Use a new output path in the ignored `data/` directory.

```bash
python -m app.spectral_validation \
  --table data/GnpsTable_0_202611191518.txt \
  --mgf data/GnpsMgf_0_202611191518.mgf \
  --benchmark data/gnps_b894e53d_benchmark.json \
  --output data/spectral_validation.json \
  --all-pairs
```

Omit `--all-pairs` for a quicker reference-only run. The reference is GNPS1 FBMN release_28.2, job `b894e53d1bb44e86b8b817d284df5c93`. The CLI checks the normalized quantification table hash, feature IDs, and MS/MS availability. It records source and benchmark SHA-256 hashes; the benchmark does not contain a reference MGF byte hash.

## Method and scope

Each scenario changes one variable relative to the baseline: modified cosine, square-root intensity weighting and L2 normalization, precursor exclusion ±17 Da, centered top-six ±50 Da window, fragment tolerance 0.05 Da, cosine strictly >0.70 and at least six matches. The alternatives are minimum matches 5 or 7; direct cosine; linear intensity; top 8 or 10; ±25 Da window; and 0.02 or 0.10 Da fragment tolerance. The score threshold is unchanged. No new dependencies. Preprocessed spectra and calculated comparisons are reused between identical configurations.

The report contains per-scenario parameters, classification counts, reference-pair scores and matched-peak counts, direct/shifted match counts, retained peak counts, baseline matched-fragment evidence, preprocessing profiles for reference endpoints (original peak indices, raw intensities and normalized weights), coverage, reference cosine MAE, and source provenance. `preprocessing_profile_id` links each scenario to its profile. With `--all-pairs`, candidate-edge counts, precision relative to the reference and Jaccard overlap are also recorded. Reference-only runs omit these metrics. Same-polarity spectra below the minimum peak count are still evaluated for diagnosis; they cannot pass the candidate threshold. The full comparison counts may therefore differ from the production scorer's early-skipping count. Graph filtering is deliberately not applied. All metrics are candidate-stage agreement, not chemical accuracy.

## Measured initial results

On the calibration export, the baseline reproduces 184 candidates and 163 shared reference edges. Of 330 GNPS distinct-feature edges, 163 pass both thresholds, 152 fail only the matched-peak threshold, 2 fail only the score threshold, and 13 fail both. The exported GNPS edge TSV does not include GNPS fragment match counts or identities, so these are Wooster-side failure classifications only.

| Configuration | Candidates | Shared GNPS edges | Candidate Jaccard |
| --- | ---: | ---: | ---: |
| Baseline | 184 | 163 | 0.4644 |
| Minimum 5 matches | 286 | 238 | 0.6296 |
| Minimum 7 matches | 104 | 97 | 0.2878 |
| Direct cosine | 140 | 126 | 0.3663 |
| Linear intensity | 197 | 154 | 0.4129 |
| Top 8 peaks | 295 | 244 | 0.6404 |
| Top 10 peaks | 350 | 280 | 0.7000 |
| ±25 Da window | 352 | 294 | 0.7577 |
| 0.02 Da tolerance | 140 | 131 | 0.3864 |
| 0.10 Da tolerance | 202 | 165 | 0.4496 |

The strongest tested single-factor change is a narrower centered window, but this does not demonstrate the GNPS implementation's actual window semantics. The supplied GNPS written methodology states ±50 Da. Do not adopt new production settings merely because they improve agreement on the same benchmark. Investigate the release-specific implementation, compare retained fragment lists where available, and validate on an independent known-standard dataset and GNPS2 before making scientific claims. The original network and its 181 retained edges remain unchanged.

## Tests

```bash
python -m pytest -q tests/test_spectral_validation.py
WOOSTER_TEST_DATA="$PWD/data" python -m pytest -v
```

The second command requires the original calibration files, benchmark JSON and original experimental graph artifact. The validation report is local research output and must remain Git-ignored. Do not add data files to version control.
