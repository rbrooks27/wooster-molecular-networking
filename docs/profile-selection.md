# Browser-based saved preprocessing profile selection

## Purpose and scope

The explorer now selects prebuilt network artifacts through the browser; it does not rerun preprocessing, scoring, or graph construction. The original centered profile and source-informed fixed-bin profile remain separate research artifacts. No changes were made to either scientific algorithm or to the data files.

| Profile ID | Saved artifact in `data/` | Edges on the calibration dataset at the saved floor |
| --- | --- | ---: |
| `wooster-centered-v1` | `experimental_network.json` | 181 |
| `gnps-compatible-experimental-v1` | `experimental_network_gnps_profile.json` | 330 |

The numbers above describe the calibration dataset only. They are not hardcoded into the UI. Actual statistics come from the selected graph. The fixed-bin profile reproduced the GNPS reference edge set on that dataset; this does not establish general GNPS equivalence or chemical accuracy.

## Launch

Build both artifacts using the commands in `docs/preprocessing-profiles.md`. Stop the previous Uvicorn server, then launch without an override:

```bash
unset WOOSTER_NETWORK_FILE
python -m uvicorn app.main:app --reload --host 127.0.0.1 --port 8000
```

The browser prefers the fixed-bin profile when its artifact exists, then the original centered profile when only that artifact exists. If neither is built, the clearly labeled synthetic demonstration opens. A missing named profile is disabled in the list; rebuild it and reload to rediscover it. A corrupt or mislabeled selected artifact produces an error rather than loading another graph. An explicit `WOOSTER_NETWORK_FILE` override is still supported as a separate server-configured choice and takes precedence on startup, even when missing (in that case an error is displayed). The browser selection is not persisted across reloads.

## API contract

- `GET /api/experimental/profiles` returns allowlisted profile IDs, display labels, file-existence flags, and a default selection. It does not expose local paths. File existence does not imply a valid graph; validation occurs at load time.
- `GET /api/experimental/network?profile=gnps-compatible-experimental-v1` reads the named artifact and returns the saved graph at its original floor.
- `GET /api/experimental/network/export?profile=gnps-compatible-experimental-v1&min_similarity=0.95` exports the selected graph at the requested view threshold. Filenames include the selection ID.
- Omission of `profile` preserves the historical API default (`experimental_network.json` or the trusted environment override). Browser startup uses the catalog instead of the historical endpoint default. The health endpoint retains its legacy `mode` field; the browser does not use it to determine profile selection.
- Unknown profile IDs (including paths) return 422; missing artifacts return 404; unreadable, invalid or mismatched profile artifacts return 503. Threshold validation remains unchanged.
- The named profile must match parsed saved preprocessing parameters and any explicit metadata profile ID. Legacy centered artifacts without profile metadata remain supported. A named profile describes its preprocessing family; saved custom parameter values are not silently replaced by presets.

## UI state and reproducibility

On each selection, the previous payload, graph, inspector, comparison slots, search, and view threshold are reset. The graph starts at the selected artifact's score floor. Controls that require a loaded graph are disabled until loading succeeds. Request sequence checks ignore obsolete responses when the researcher switches profiles quickly. Export uses the successfully loaded selection and the applied display threshold. The synthetic dataset remains independent, and theme selection is unaffected.

Artifacts are read-only and graph filtering is still performed on saved edges. The next arbitrary-pair comparison API should use the same explicit selection and exact saved preprocessing parameters, not just the profile name. No arbitrary-pair calculation or mirror plot is introduced in this patch.

## Verification

Run `WOOSTER_TEST_DATA="$PWD/data" python -m pytest -v` with both saved artifacts and original data. Twelve new test cases cover catalog defaults, legacy access, filtering/export equality, immutability, missing and invalid files, allowlist rejection, operator overrides and real saved network statistics. Expected combined suite: 99 tests with all real data supplied.

Browser acceptance: load fixed-bin (330 relationships), switch to centered (181), switch back; inspect a feature and verify selections clear when switching; adjust cutoff and download JSON, check the profile and cutoff in its metadata; test synthetic separation and both themes. No server restart is needed to switch between the two built profiles.
