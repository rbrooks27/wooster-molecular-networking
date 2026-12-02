# On-demand spectral comparison (Phase 2.4)

Baseline: `v0.3.0-mvp` (`f3b7165`). The comparison API is read-only and does not create, remove, or re-rank saved network edges. Both existing graph artifacts are retained unchanged; this feature needs no new dependency or regenerated network.

## User workflow

1. Start the application normally (`python -m uvicorn app.main:app --reload --host 127.0.0.1 --port 8000`). Keep the original MS-DIAL GNPS-ready table and MGF, and both saved graph JSON files in `data/`.
2. Choose an experimental preprocessing profile. Select two distinct MS/MS features by graph click or search (including spectral isolates). The first goes into A (red), the second into B (blue), as before.
3. Click **Compare MS/MS** in the inspector. The full-width comparison workspace opens below the graph. Initial comparison lazily imports the original source files; subsequent comparisons reuse the verified dataset.
4. Inspect standard and modified cosine, match counts, signed B-minus-A precursor m/z difference, retained/raw peak counts, and saved graph membership. Choose the matching method to update highlighted peaks and fragment evidence. Select processed/raw, hover near a peak, and set or reset an m/z range.
5. Export comparison JSON (includes both scores, complete raw/processed arrays, evidence, selected plot settings, exact parameters, provenance and graph revision). Network export remains separate. Switching profile, dataset or selected pair invalidates comparison results; changing the display cutoff does not rescore.

## API

`GET /api/experimental/compare?a=100&b=1015&profile=gnps-compatible-experimental-v1&include_raw=true`

- `a` and `b`: distinct feature identifiers in the selected saved network, not arbitrary filesystem paths.
- `profile`: required allowlisted profile ID or `configured` alias. All preprocessing parameters and the fragment tolerance come from the graph metadata, not from defaults or client-specified values.
- `revision`: optional 64-character graph fingerprint from `metadata.comparison_revision` in the network response. The browser supplies it. A changed saved graph yields HTTP 409; the user must reload the network. Revision is independent of display threshold.
- `include_raw`: false by default for compact clients; the browser explicitly requests true to enable raw/processed toggling and full JSON export.
- HTTP 404 for unknown features/missing graph; 422 for self-pairs, missing MS/MS, opposite polarity or empty processed spectrum; 503 for absent/inconsistent source files, invalid provenance or evidence. A valid comparison with no matching fragments returns zero, not an error. A score below the inclusion threshold is still reported.

The response includes feature records A and B in the selected order. Evidence uses canonical lexicographic source/target IDs, so reversing the selection preserves the computed scores and canonical matches; B-minus-A precursor difference changes sign. Raw indices are zero-based in the imported MGF block. Modified cosine falls back to direct cosine when the existing charge rules require it. Both methods use the existing greedy one-to-one matcher, not an optimal assignment algorithm.

## Data integrity and memory

The API resolves only provenance filenames within the local `data/` directory. A trusted operator's graph override still expects its referenced input files in `data/`. The original importer verifies join metadata and computes SHA-256; comparison verifies both hashes, dataset provenance, feature IDs, m/z, RT, adduct, charge, and raw peak counts against the selected graph. A single in-process dataset cache (keyed by file paths, stat signatures and expected hashes) is shared between the two profiles and guarded against duplicate cold imports. A changed file signature forces re-import. Cache entries contain mutable arrays internally but the service does not modify them. No persistent source cache, database or cross-worker coordination is introduced. The first request can be expensive; the original 7.7 million exported peaks require roughly 123 MB of numeric array storage, plus Python and API overhead. Only the two selected spectra are preprocessed per request. The raw response is not decimated; a very large spectrum pair may be expensive to transfer and render. The system assumes local, operator-controlled files, not concurrently edited hostile inputs.

## Scientific semantics

The network status is assessed against the saved graph's configured method and original strict cosine / inclusive minimum matched-peaks thresholds:

| Status | Meaning |
|---|---|
| `retained` | Relationship is present in saved graph; browser separately notes whether the current display cutoff hides it. |
| `eligible_not_retained` | Recomputed score and matched count pass candidate thresholds, but the pair is absent from the saved graph. Does not claim which filter removed it. |
| `below_score` | Fails the saved cosine requirement only. |
| `below_matched_peaks` | Fails the saved minimum matched count only. |
| `below_both` | Fails both requirements. |

Scores and matches of a retained edge must agree with saved evidence; otherwise the request fails rather than silently displaying inconsistent evidence. Matching is computed on retained, normalized peaks. Plot height uses original intensity divided by the full displayed spectrum's base-peak intensity (independently per spectrum), *not* the square-root/L2 scoring weight. Raw view means the unfiltered exported MGF peaks, not raw instrument acquisition. Bold sticks mark matched peaks; dashed bold sticks mark precursor-shifted matches. Sticks are always positioned at observed m/z, not shifted to artificially align. The lower axis uses mirrored positive magnitudes. The matched-fragment table provides exact masses, indices, shifts, residual errors and score contributions, independent of the visible range. Raw zero-intensity peaks are preserved in export. Hover identifies a nearby peak by m/z on the corresponding half; dense overlaps can require range zoom or inspection of the JSON. Scientific canvas remains white in both appearance modes.

## Reproduction and checks

```bash
WOOSTER_TEST_DATA="$PWD/data" python -m pytest -v
curl --get 'http://127.0.0.1:8000/api/experimental/compare' \
  --data-urlencode 'a=100' --data-urlencode 'b=1015' \
  --data-urlencode 'profile=gnps-compatible-experimental-v1'
```

On the calibration dataset, features 100 and 1015 are a non-edge pair in both profiles: modified cosine approximately 0.08779 (fixed-bin) versus 0.07068 (centered). In the fixed-bin profile, standard cosine is approximately 0.00012, with one direct match, while modified cosine has four matches. Fixed-bin retained pair 1015/1213 has modified cosine approximately 0.77208. These examples are reproducibility checks, not chemical ground truth. All original 99 tests remain; 16 new cases exercise the actual importer, graph membership, exact evidence, missing/unscorable spectra, profile compatibility, canonical orientation, stale revisions, cache invalidation, provenance and the original dataset. No graph regeneration or GNPS call is required for interactive comparison.

Local acceptance: compare both example pairs; switch between profiles; verify raw/processed peak counts and evidence, export JSON, alter the similarity slider without changing the computed scores, clear selections, and switch to synthetic mode. Confirm graph counts stay 181/330 at the respective saved floor. Validate keyboard controls and the normal Cytoscape CDN environment. This is not full scientific accessibility conformance, chemical identification validation or independent GNPS2 validation.
