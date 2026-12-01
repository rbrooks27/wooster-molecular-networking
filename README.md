# Wooster Molecular Networking (Prototype)

An early software prototype for the **College of Wooster Senior Independent Study** in Chemistry and Computer Science.

**Status: Experimental backend, synthetic website.** The offline pipeline imports verified MS-DIAL exports, calculates spectral similarity and constructs experimental graphs. The browser still displays synthetic data. No chemical identification is performed.

## What works now

- Interactive molecular-feature graph with [Cytoscape.js](https://js.cytoscape.org/)
- Python [FastAPI](https://fastapi.tiangolo.com/) backend and [NetworkX](https://networkx.org/) graph model
- Adjustable threshold for **illustrative** edge weights
- Clickable nodes/edges with metadata inspector
- Search for feature IDs, zoom/drag/fit graph
- JSON export with threshold, graph data, and provenance disclaimer
- Automated API tests

## Windows setup (Git Bash + VS Code)

Requires Python 3.10+ and internet access to load the browser's Cytoscape.js library from jsDelivr.

```bash
cd wooster-molecular-networking
python -m venv .venv
source .venv/Scripts/activate
python -m pip install -r requirements-dev.txt
python -m uvicorn app.main:app --reload
```

Open **http://127.0.0.1:8000** for the website or **http://127.0.0.1:8000/docs** for the API documentation.

If you downloaded this project as a ZIP instead of cloning a GitHub repository, unzip it and run the same setup commands starting at `cd wooster-molecular-networking`.

### Run tests

```bash
python -m pytest -q
```

## Project structure

```text
wooster-molecular-networking/
├── app/
│   ├── __init__.py
│   ├── main.py               # FastAPI entrypoint and network/export endpoints
│   ├── network.py            # NetworkX synthetic graph and feature metadata
│   └── static/
│       ├── index.html        # UI
│       ├── styles.css        # Styling
│       └── app.js            # Cytoscape.js graph interaction
├── tests/
│   └── test_app.py
├── requirements.txt
├── requirements-dev.txt
├── .gitignore
└── README.md
```

## API

- `GET /api/health`: current app status
- `GET /api/network?min_similarity=0.60`: nodes, edges, graph summary, provenance
- `GET /api/network/export?min_similarity=0.60`: download JSON file

The edge values are intentionally **not** calculated from MS/MS spectra. Filtering them is a UI demo, not a validated chemical analysis.

## Next milestones

1. Define a versioned **MS-DIAL feature + MS/MS export data contract** (MGF/MSP and table identifiers).
2. Add a local importer with data validation, positive/negative polarity, missing-MS/MS handling, and file provenance.
3. Implement and test fragment-peak matching and cosine similarity (including tolerance and minimum matched-peaks rules).
4. Create networks with user-selected thresholds, retention-time/mass metadata, and explicit identification-confidence fields.
5. Test against known hand-computed spectra, documented GNPS outputs, and representative Wooster datasets.
6. Add persistent analyses and more robust export. Decide whether authentication is needed before deployment.




## Experimental import checkpoint

The website remains in synthetic-demo mode. The independent importer currently supports the exact MS-DIAL 5 GNPS-ready TSV/MGF export dialect; it is not a general raw MS data parser. Place the two matched export files in a local ignored `data/` directory. Do not commit research inputs.

```bash
python -m app.importers.msdial \
  --table data/GnpsTable_0_202611191518.txt \
  --mgf data/GnpsMgf_0_202611191518.mgf
```

The importer validates unique feature IDs, exact `Alignment ID`/`SCANS` joins, MS/MS flags, adducts, precursor m/z and RT agreement (0.001 Da and 0.001 min export-rounding checks, not spectral matching tolerances), and finite nonnegative intensities. It preserves candidate annotations and sample abundance values, retains features lacking MS/MS, records SHA-256 digests of source bytes, and stores fragment arrays in memory. The input files are not modified. Embedded spectral text in the table is not copied into memory; the MGF is the authoritative fragment source for this adapter. No chemical identification or spectral scoring is performed.

Run normal tests with `python -m pytest -v`. Run the optional real-data regression with `WOOSTER_TEST_DATA="$PWD/data" python -m pytest -v` using the named calibration exports. Acquisition metadata and validated standard identities are not yet supplied. Future adapters must be validated separately.

### Offline spectral scoring (experimental)

After importing the GNPS-ready files, compute independent candidate relationships:

```bash
python -m app.score_dataset \
  --table data/GnpsTable_0_202611191518.txt \
  --mgf data/GnpsMgf_0_202611191518.mgf \
  --benchmark data/gnps_b894e53d_benchmark.json \
  --output data/candidate_edges.json
```

The benchmark is optional and is used only to measure agreement; it does not
supply scores to the algorithm. The output records input hashes, configuration,
raw peak indices, matched fragment masses, shifts, residual errors, and score
contributions. Defaults remove peaks within ±17 Da of the precursor and retain
peaks ranking in the top six in their own ±50 Da windows (ties by source index).
Square-root intensity weighting followed by L2 normalization is a Wooster v1
choice, not verified as identical to GNPS. The matcher uses greedy one-to-one
alignment with a 0.05 Da fragment tolerance; it is not an optimal assignment
solver. Modified cosine permits direct and precursor-m/z-shifted alignment for
same-polarity singly charged precursors. Other same-polarity pairs use direct
cosine, and opposite polarities are not compared. The precursor tolerance used
by GNPS is not treated as a proximity gate for different-feature networking.

Candidate edges require score > 0.7 and at least 6 matched peaks by default;
`--min-matched-peaks 7` reproduces the literal written GNPS description instead.
Use `--method cosine` for direct-only scoring or `--intensity-power 1` for linear
intensities. Neither cutoff choice establishes exact GNPS parity. Top-K and
component filtering, UI integration, and scientific validation remain separate.
These results are candidate relationships, not confirmed chemical identities.

Run `WOOSTER_TEST_DATA="$PWD/data" python -m pytest -v` to include the real-data
regression tests. The experimental data and generated outputs remain Git-ignored.

### Experimental graph construction (offline)

After generating `data/candidate_edges.json`, run:

```bash
python -m app.experimental_network \
  --table data/GnpsTable_0_202611191518.txt \
  --mgf data/GnpsMgf_0_202611191518.mgf \
  --candidates data/candidate_edges.json \
  --benchmark data/gnps_b894e53d_benchmark.json \
  --output data/experimental_network.json
```

The candidate artifact must match the imported source hashes and provenance.
The graph builder checks unique canonical endpoints, score thresholds, fragment
indices, original peak masses, mass errors and summed score contributions.
These checks do not independently recalculate the preprocessing or cosine scores.
It ranks candidate neighbors once, retains reciprocal top-K edges (default 10),
then removes the weakest edges within oversized components until each contains
at most 100 nodes. Ties are resolved by lexical feature identifiers. These
are documented Wooster rules, not verified exact GNPS implementation parity.
Use `--top-k` and `--max-component-size` to change graph construction without
rescoring. All feature nodes remain, including features with no MS/MS.

The export contains `metadata`, `stats`, `nodes`, and `edges`, with source
provenance, candidate-artifact hash, graph settings and matched-fragment evidence.
MS-DIAL candidate annotation counts are not GNPS spectral-library hit counts.
The optional GNPS benchmark is consulted after graph construction; agreement is
not a measure of chemical identification accuracy. The saved candidate floor
limits which relationships can be recovered without rescoring. Graph construction
runtime excludes import, scoring, benchmark comparison and JSON serialization.
### Experimental website (local)

Generate `data/experimental_network.json` with the command above, then run
`python -m uvicorn app.main:app --host 127.0.0.1 --port 8000` and open
`http://127.0.0.1:8000`. The browser defaults to Experimental if the artifact
exists; the Synthetic demo is still selectable. Set `WOOSTER_NETWORK_FILE` to
load a different trusted local graph artifact. No data upload or remote job
submission is required. The browser still uses the existing pinned Cytoscape.js
CDN dependency, so interactive graph rendering needs access to that asset.

The experimental API is `/api/experimental/network` and its JSON export is
`/api/experimental/network/export`. Optional `min_similarity` must be at or above
the saved candidate floor. This filters retained edges only, not raw spectra,
and does not rerank neighbors or recover removed edges. All feature records are
retained in the API/export; the graph initially shows connected nodes and search
can select isolates. Counts refer to the complete filtered graph, not just the
rendered nodes. Benchmark metrics and `build_stats` describe the original saved
network, while current degree, component membership and edge counts reflect the
view. The comparison slots inspect metadata and saved matched-fragment evidence;
full spectral plots, arbitrary pair rescoring and persistent tabs are future work.

Run `WOOSTER_TEST_DATA="$PWD/data" python -m pytest -v` after graph generation
for real-data regressions, including the experimental API. This is a local
research prototype, not an authenticated public service.
