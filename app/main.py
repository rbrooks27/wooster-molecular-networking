"""FastAPI application for molecular networking. Website, graph API, and reproducible demo JSON export."""

# Import standard libraries and fastapi modules
from pathlib import Path 
import json 
from fastapi import FastAPI, Query
from fastapi.responses import FileResponse, Response
from fastapi.staticfiles import StaticFiles
from .network import build_network

ROOT = Path(__file__).resolve().parent
STATIC = ROOT / "static"

app = FastAPI(
    title="Wooster Molecular Networking",
    description="A FastAPI application for molecular networking. Prototype website. Synthetic data only; no compound identification.",
    version="0.1.0",   
)

app.mount("/static", StaticFiles(directory=STATIC), name="static")

@app.get("/", include_in_schema=False)
def home():
    return FileResponse(STATIC / "index.html")

@app.get("/api/health")
def health():
    return {"status": "ok", "app_version": "0.1.0", "mode": "synthetic-demo"}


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