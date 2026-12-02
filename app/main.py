"""FastAPI application for molecular networking. Website, graph API, and reproducible demo JSON export."""

# Import standard libraries and fastapi modules
from pathlib import Path 
import json
import os
import logging
from typing import Literal
from fastapi import FastAPI, Query, HTTPException
from fastapi.responses import FileResponse, Response
from fastapi.staticfiles import StaticFiles
from .network import build_network
from .experimental_view import load_graph, filter_graph
from .spectral_comparison import (graph_revision, source_dataset, compare_pair,
                                  ComparisonUnavailable, UnknownFeature, UnsupportedPair)
from .spectral import CENTERED_PROFILE, FIXED_BIN_PROFILE, parse_preprocessing, preprocessing_profile

ROOT = Path(__file__).resolve().parent
STATIC = ROOT / "static"

app = FastAPI(
    title="Wooster Molecular Networking",
    description="Local experimental network explorer and separate synthetic demo; no confirmed compound identification.",
    version="0.1.0",   
)

app.mount("/static", StaticFiles(directory=STATIC), name="static")

@app.get("/", include_in_schema=False)
def home():
    return FileResponse(STATIC / "index.html")

@app.get("/api/health")
def health():
    catalog = profile_catalog()
    available = any(item["available"] for item in catalog["profiles"])
    if os.environ.get("WOOSTER_NETWORK_FILE"):
        available = experimental_path().is_file()
    return {"status": "ok", "app_version": "0.1.0", "mode": "synthetic-demo",
            "experimental_available": available}


@app.get("/api/network")
def network(min_similarity: float = Query(default=0.60, ge=0, le=1)):
    return build_network(min_similarity)


@app.get("/api/network/export")
def export_network(min_similarity: float = Query(default=0.60, ge=0, le=1)):
    payload = json.dumps(build_network(min_similarity), indent=2)
    return Response(
        content=payload,
        media_type="application/json",
        headers={"Content-Disposition": 'attachment; filename="wooster-demo-network.json"'},
    )

# The browser chooses an allowlisted artifact, never a user-supplied filesystem path.
ProfileSelection = Literal['wooster-centered-v1', 'gnps-compatible-experimental-v1', 'configured']
DATA_ROOT = ROOT.parent / 'data'


def profile_paths():
    paths = {
        CENTERED_PROFILE: DATA_ROOT / 'experimental_network.json',
        FIXED_BIN_PROFILE: DATA_ROOT / 'experimental_network_gnps_profile.json',
    }
    if os.environ.get('WOOSTER_NETWORK_FILE'):
        paths['configured'] = Path(os.environ['WOOSTER_NETWORK_FILE'])
    return paths


def experimental_path() -> Path:
    # Preserve the historical no-profile API contract, including the local override.
    paths = profile_paths()
    return paths.get('configured', paths[CENTERED_PROFILE])


def profile_catalog():
    paths = profile_paths()
    labels = {CENTERED_PROFILE: 'Wooster centered (original)',
              FIXED_BIN_PROFILE: 'GNPS-compatible (experimental)',
              'configured': 'Server-configured artifact'}
    profiles = [{'id': key, 'label': labels[key], 'available': path.is_file()}
                for key, path in paths.items()]
    # Honor an explicit operator override even if missing: surface its error, not demo data.
    default = 'configured' if 'configured' in paths else next(
        (key for key in (FIXED_BIN_PROFILE, CENTERED_PROFILE) if paths[key].is_file()), None)
    return {'profiles': profiles, 'default_profile': default}


@app.get('/api/experimental/profiles')
def experimental_profiles():
    return profile_catalog()


def selected_graph(profile: ProfileSelection | None = None):
    try:
        path = experimental_path() if profile is None else profile_paths().get(profile)
        if path is None:
            raise FileNotFoundError('Profile is not configured')
        payload = load_graph(path)
        # Explicit selection must agree with the saved preprocessing provenance, not just its filename.
        if profile is not None:
            meta = payload['metadata']
            actual = preprocessing_profile(parse_preprocessing(meta['scoring_parameters']))
            if meta.get('preprocessing_profile', actual) != actual:
                raise ValueError('Inconsistent saved preprocessing profile')
            if profile != 'configured' and actual != profile:
                raise ValueError('Saved artifact does not match selected preprocessing profile')
    except FileNotFoundError:
        raise HTTPException(404, "Experimental graph not found. Run app.experimental_network first.")
    except (OSError, ValueError, KeyError, TypeError, OverflowError):
        logging.getLogger(__name__).exception("Invalid local experimental graph")
        raise HTTPException(503, "Experimental graph is unreadable or invalid. Rebuild the graph artifact.")
    return payload


def experimental_payload(min_similarity: float | None, profile: ProfileSelection | None = None):
    payload = selected_graph(profile)
    try:
        result = filter_graph(payload, min_similarity)
        result['metadata']['comparison_revision'] = graph_revision(payload)
        return result
    except ValueError as exc:
        raise HTTPException(422, str(exc))


@app.get("/api/experimental/network")
def experimental_network(min_similarity: float | None = Query(default=None, ge=0, le=1),
                         profile: ProfileSelection | None = Query(default=None)):
    return experimental_payload(min_similarity, profile)


@app.get("/api/experimental/network/export")
def experimental_export(min_similarity: float | None = Query(default=None, ge=0, le=1),
                        profile: ProfileSelection | None = Query(default=None)):
    payload = experimental_payload(min_similarity, profile)
    filename = f"wooster-{profile}-network.json" if profile else "wooster-experimental-network.json"
    return Response(content=json.dumps(payload, indent=2, allow_nan=False), media_type="application/json",
                    headers={"Content-Disposition": f'attachment; filename="{filename}"'})


@app.get('/api/experimental/compare')
def experimental_compare(a: str = Query(min_length=1, max_length=128),
                         b: str = Query(min_length=1, max_length=128),
                         profile: ProfileSelection = Query(),
                         revision: str | None = Query(default=None, min_length=64, max_length=64),
                         include_raw: bool = Query(default=False)):
    graph = selected_graph(profile)
    current_revision = graph_revision(graph)
    if revision is not None and revision != current_revision:
        raise HTTPException(409, 'Saved network changed. Reload the network before comparing.')
    # Check graph membership before expensive cold import.
    nodes = {n['id']: n for n in graph['nodes']}
    if a == b:
        raise HTTPException(422, 'Select two distinct features.')
    for fid in (a, b):
        if fid not in nodes:
            raise HTTPException(404, 'Unknown feature in selected network.')
        if not nodes[fid]['has_msms']:
            raise HTTPException(422, f'Feature {fid} has no MS/MS spectrum.')
    try:
        dataset = source_dataset(graph, DATA_ROOT)
        result = compare_pair(graph, dataset, a, b, include_raw=include_raw)
        result['comparison_revision'] = current_revision
        return result
    except UnknownFeature as exc:
        raise HTTPException(404, str(exc)) from exc
    except UnsupportedPair as exc:
        raise HTTPException(422, str(exc)) from exc
    except ComparisonUnavailable as exc:
        raise HTTPException(503, str(exc)) from exc
