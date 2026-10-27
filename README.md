# Wooster Molecular Networking (Prototype)

An early software prototype for the **College of Wooster Senior Independent Study** in Chemistry and Computer Science.

**Status: Proof of concept.** The included dataset and all graph weights are **synthetic**. The application does not yet import MS-DIAL exports, compute experimental MS/MS similarity, or identify chemicals.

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



