# Versioned preprocessing profiles

Development baseline: spectral-validation commit `cb2dbde` (following `v0.1.1-mvp`).

## Purpose and design

The original centered-window analysis is reproducible and remains the default. A second, opt-in preprocessing profile promotes the source-informed fixed-bin hypothesis from the offline window-validation module to the normal scoring and graph-construction pipeline. Both paths use the same original greedy cosine/modified-cosine engine and graph filters. The diagnostic and application share one fixed-bin implementation; no benchmark edges or scores participate in network generation.

| Setting | `wooster-centered-v1` | `gnps-compatible-experimental-v1` |
| --- | --- | --- |
| Window semantics | Centered, +/-50 Da | Non-overlapping 50 m/z bins, anchored at zero |
| Selection | Top six in centered neighborhood | Top six per bin |
| Precursor exclusion | +/-17 Da before window ranking | +/-20 Da after bin ranking, no refill |
| Intensity | Positive peaks, square root then L2 normalization | Same |
| Scoring defaults | Modified cosine, 0.05 Da, score > 0.70, >=6 matched peaks | Same |
| Graph defaults | Mutual Top-K 10, component cap 100 | Same |

Bins are half-open [0,50), [50,100), etc. Ties favor the earlier raw peak index. Precursor exclusion is inclusive. Spectral inputs are validated, raw arrays and fragment indices are preserved, and comparisons across differing preprocessing configurations are rejected. A profile names the versioned window algorithm; actual numerical parameters (including any CLI intensity-weighting override) are always recorded separately.

## Reproduce the new network without replacing the baseline

Run from the repository root after providing the original calibration exports and optional GNPS reference under the ignored `data/` directory.

```bash
python -m app.score_dataset \
  --profile gnps-compatible-experimental-v1 \
  --table data/GnpsTable_0_202611191518.txt \
  --mgf data/GnpsMgf_0_202611191518.mgf \
  --benchmark data/gnps_b894e53d_benchmark.json \
  --output data/candidate_edges_gnps_profile.json

python -m app.experimental_network \
  --table data/GnpsTable_0_202611191518.txt \
  --mgf data/GnpsMgf_0_202611191518.mgf \
  --candidates data/candidate_edges_gnps_profile.json \
  --benchmark data/gnps_b894e53d_benchmark.json \
  --output data/experimental_network_gnps_profile.json
```

The benchmark is optional: omit its flag and value if unavailable. Do not replace `candidate_edges.json` or `experimental_network.json`; the existing real-data API regression deliberately targets the original centered-profile artifact. Legacy artifacts without a profile field are interpreted as centered configurations. New candidates contain `parameters.preprocessing_profile` plus the exact preprocessing and scoring configuration. The graph copies these parameters and exposes `metadata.preprocessing_profile`; the browser includes the name in the dataset notice. The candidate-artifact hash is still recorded by the graph CLI.

## Explore either profile

```bash
# Explicitly opt into the new local artifact for this server process
WOOSTER_NETWORK_FILE="$PWD/data/experimental_network_gnps_profile.json" \
  python -m uvicorn app.main:app --host 127.0.0.1 --port 8000
```

Stop the server with Ctrl+C. Launch without `WOOSTER_NETWORK_FILE` to use the original saved `data/experimental_network.json` (or explicitly set that path). The existing synthetic demo and API routes remain unchanged. This release does not add a browser-based profile switch or run scoring in the browser.

## Regression expectations

On the supplied positive-mode calibration dataset (GNPS1 job `b894e53d1bb44e86b8b817d284df5c93`, release_28.2), default fixed-bin parameters retain 15,465 fragment peaks from 584 spectra, produce 348 candidates, and retain 330 final edges. All 330 distinct-feature reference edges are recovered, with Jaccard 1.0 and shared-score MAE approximately 0.00002320018. The original profile remains at 8,290 retained peaks, 184 candidates, 181 final edges, and 163 shared edges.

```bash
WOOSTER_TEST_DATA="$PWD/data" python -m pytest -v
```

The additional tests check profile selection and serialization, window/precursor behavior, invalid peaks, cross-profile rejection, legacy artifact compatibility, mismatched profile metadata, API and export provenance, and real-data graph agreement.

## Scientific limitations

This is agreement with one benchmark dataset, not universal GNPS parity or chemical identification accuracy. The exact deployed upstream source revision is not pinned. The same dataset was used for hypothesis development and evaluation, so independent validation is essential. GNPS2 comparison and reference-standard identity validation remain outstanding. The profile name describes the experimental compatibility objective, not a certification. See `spectral-validation.md` and `window-validation.md` for the investigation history. No change was made to the underlying cosine matcher, graph ranking, upstream MS-DIAL importer, or branded CSS.
