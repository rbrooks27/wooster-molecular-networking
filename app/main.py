"""FastAPI application for molecular networking. Website, graph API, and reproducible demo JSON export."""

# Import standard libraries and fastapi modules
from pathlib import Path 
import json
import os
import logging
from fastapi import FastAPI, Query, HTTPException
from fastapi.responses import FileResponse, Response
from fastapi.staticfiles import StaticFiles
from .network import build_network
from .experimental_view import load_graph, filter_graph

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
    return {"status": "ok", "app_version": "0.1.0", "mode": "synthetic-demo",
            "experimental_available": experimental_path().is_file()}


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

def experimental_path() -> Path:
    return Path(os.environ.get("WOOSTER_NETWORK_FILE", ROOT.parent / "data" / "experimental_network.json"))


def experimental_payload(min_similarity: float | None):
    try:
        payload = load_graph(experimental_path())
    except FileNotFoundError:
        raise HTTPException(404, "Experimental graph not found. Run app.experimental_network first.")
    except (OSError, ValueError, KeyError, TypeError, OverflowError):
        logging.getLogger(__name__).exception("Invalid local experimental graph")
        raise HTTPException(503, "Experimental graph is unreadable or invalid. Rebuild the graph artifact.")
    try:
        return filter_graph(payload, min_similarity)
    except ValueError as exc:
        raise HTTPException(422, str(exc))


@app.get("/api/experimental/network")
def experimental_network(min_similarity: float | None = Query(default=None, ge=0, le=1)):
    return experimental_payload(min_similarity)


@app.get("/api/experimental/network/export")
def experimental_export(min_similarity: float | None = Query(default=None, ge=0, le=1)):
    payload = experimental_payload(min_similarity)
    return Response(content=json.dumps(payload, indent=2, allow_nan=False), media_type="application/json",
                    headers={"Content-Disposition": 'attachment; filename="wooster-experimental-network.json"'})
