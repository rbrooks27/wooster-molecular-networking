# Spectral viewer refinement (Phase 2.4.1)

Baseline: `v0.4.0-mvp` (`6698931`). This is a frontend-only change. The MS-DIAL importer, spectral preprocessing and scoring, comparison API, saved graph artifacts, Cytoscape layout configuration and institutional color tokens are unchanged.

## Layout

- The workspace grid aligns panels to their own intrinsic heights, so long inspector content no longer stretches the graph card beyond its legend. The inspector is modestly wider on desktop, with bounded scrolling and reduced empty-state padding. Fragment evidence is a native, initially collapsed disclosure; its table scrolls within the inspector, retaining all numeric digits.
- The heading may wrap as a unit, with controls grouped and aligned at their bottom edges. At 1250px and below, the controls form a deliberate second row. At mobile widths, the controls can wrap inside the available width. Existing IDs and graph layout configuration are preserved.
- The graph canvas retains its previous height. No graph fit or relayout is triggered by a spectral gesture.

## Spectral viewport

`app/static/spectral-figure.js` is a dependency-free shared scene generator and renderer. Canvas draws the interactive view and PNG; SVG draws a vector-oriented print figure. Binary search selects only visible masses from the sorted spectral arrays. `requestAnimationFrame` coalesces viewport redraws. No display decimation, mass shifting or analytical recalculation is performed. All intensities are scaled against the full raw or processed base peak, as appropriate. Canonical source/target raw indices determine match styling even if A and B are selected in reverse order.

- Drag horizontally in Zoom range mode to select a range; choose Pan to move the range. Ctrl + wheel zooms around the cursor. Double-click or Reset zoom restores the full mode range.
- Numeric inputs, +/− Zoom and left/right pan buttons provide keyboard-operable alternatives. Ranges are clamped to the full mode domain with a small minimum positive width. Changing raw/processed mode resets the range; method changes preserve it. Selection/profile changes cancel in-flight gestures and invalidate the existing comparison using the prior sequence checks.
- The comparison JSON export remains the full analytical record, including display context; the graph and score evidence are not modified.

## Publication figures

Open **Export publication figure (PNG / PDF)** under the plot. Choose current or full range, matched peaks, eight strongest visible peaks per spectrum, both, or no labels. Matched peaks are prioritized in the combined mode. Collision-aware label lanes have limited capacity; the export reports how many labels fit out of the requested candidates. The full evidence table and JSON preserve every match. Dotted neutral label leaders are distinct from red/blue observed sticks and dashed bold shifted matches.

PNG: a separate Canvas renders at 2250 × 1125 (300 DPI) or 4500 × 2250 (600 DPI); a PNG pHYs chunk records the correct physical pixel density. The figure uses a white background in both themes and a 7.5 × 3.75 in intended size. Feature IDs, precursor masses, selected/effective method, score, match count, preprocessing profile, spectral mode and displayed range are included. The exported figure contains measured peaks, not a screenshot of the site.

PDF: Print / Save PDF opens a standalone SVG figure in a popup. Select its print button, then the browser's Save as PDF option; disable browser headers/footers and retain 100% scale. CSS requests a figure-sized 7.5 × 3.75 in page; some print dialogs may substitute a standard paper size. This is not a direct PDF download. Exact print behavior depends on browser settings; popups must be allowed. Keep the JSON with the figure for full scientific provenance.

## Acceptance

From the repository root:

```bash
WOOSTER_TEST_DATA="$PWD/data" python -m pytest -v
node --test tests/browser/spectral-figure.test.cjs
node --check app/static/app.js
node --check app/static/spectral-figure.js
```

Expected: 115 Python tests and 5 JavaScript tests. Node is only needed for the optional frontend test command, not for runtime.

Launch normally with both artifacts in `data/` (do not rebuild or overwrite them):

```bash
unset WOOSTER_NETWORK_FILE
python -m uvicorn app.main:app --reload --host 127.0.0.1 --port 8000
```

At 100% browser zoom, check 1280×800, 1366×768, 1440×900, 1920×1080 and a narrow 390px viewport. Select fixed-bin features 1739 and 1655, inspect the retained relationship, expand and collapse evidence, compare MS/MS, and inspect both plot modes. Expected standard cosine 0.02932 (6 matches), modified cosine 0.93055 (17 matches), B−A precursor delta −8.05900 m/z. Verify scores, evidence and graph positions remain unchanged during gestures; check Ctrl-wheel, double-click, keyboard controls, both appearance themes, profile switching and comparison JSON. Export full/current range PNG at both resolutions and check annotation positions and printed PDF. Labels are selected, not exhaustive. Do not interpret similarity as chemical identification.

Scientific limitations remain: independent dataset validation, GNPS2 and reference-standard chemical validation are outstanding. The inherited graph contrast limitations are not addressed in this refinement. Once this feature is accepted and merged, return to the Phase 2.5 Feature Library backlog; no other milestone is included here.
