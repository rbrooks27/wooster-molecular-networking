"""Synthetic molecular-feature network for interface and API prototyping.

No edge here has been calculated from experimental MS/MS spectra. The demo
weights are hand-selected illustrative values, not measured spectral scores.
"""

from __future__ import annotations

from datetime import datetime, timezone
from typing import Any

import networkx as nx

# Synthetic, clearly non-experimental data. A feature is not necessarily an
# identified compound, and annotation is not confirmation.
FEATURES = [
    {"id": "F001", "mz": 256.1234, "rt_min": 4.23, "polarity": "+", "annotation": "Illustrative library candidate A", "annotated": True},
    {"id": "F002", "mz": 270.1390, "rt_min": 4.48, "polarity": "+", "annotation": None, "annotated": False},
    {"id": "F003", "mz": 284.1546, "rt_min": 4.81, "polarity": "+", "annotation": None, "annotated": False},
    {"id": "F004", "mz": 242.1078, "rt_min": 3.98, "polarity": "+", "annotation": "Illustrative library candidate B", "annotated": True},
    {"id": "F005", "mz": 301.2031, "rt_min": 7.16, "polarity": "-", "annotation": None, "annotated": False},
    {"id": "F006", "mz": 315.2187, "rt_min": 7.43, "polarity": "-", "annotation": None, "annotated": False},
    {"id": "F007", "mz": 329.2343, "rt_min": 7.69, "polarity": "-", "annotation": "Illustrative library candidate C", "annotated": True},
    {"id": "F008", "mz": 350.1775, "rt_min": 9.03, "polarity": "+", "annotation": None, "annotated": False},
    {"id": "F009", "mz": 183.0892, "rt_min": 2.17, "polarity": "+", "annotation": None, "annotated": False},
]

# An illustrative weighted undirected graph. These edges and numbers are not
# scientifically interpretable until replaced with validated scoring results.
SYNTHETIC_EDGES = [
    ("F001", "F002", 0.94), ("F001", "F003", 0.66),
    ("F001", "F004", 0.82), ("F002", "F003", 0.88),
    ("F002", "F004", 0.71), ("F003", "F004", 0.58),
    ("F005", "F006", 0.91), ("F006", "F007", 0.85),
    ("F005", "F007", 0.62), ("F007", "F008", 0.46),
    ("F008", "F009", 0.34),
]


def build_network(min_similarity: float = 0.60) -> dict[str, Any]:
    """Build the demo graph, retaining edges at or above the threshold.

    Isolated feature nodes are intentionally retained so the UI does not hide
    observed features solely because no edges meet the demonstration threshold.
    """
    if not 0.0 <= min_similarity <= 1.0:
        raise ValueError("min_similarity must be in [0, 1]")

    graph = nx.Graph()
    for feature in FEATURES:
        graph.add_node(feature["id"], **{k: v for k, v in feature.items() if k != "id"})
    for source, target, score in SYNTHETIC_EDGES:
        if score >= min_similarity:
            graph.add_edge(source, target, score=score)

    nodes = [{"id": feature_id, **data} for feature_id, data in graph.nodes(data=True)]
    edges = [
        {"id": f"{source}--{target}", "source": source, "target": target, "score": data["score"]}
        for source, target, data in graph.edges(data=True)
    ]

    return {
        "metadata": {
            "dataset": "Synthetic teaching/demo data",
            "data_kind": "synthetic",
            "experimental": False,
            "score_kind": "illustrative weights (NOT calculated MS/MS cosine similarity)",
            "min_similarity": min_similarity,
            "generated_at_utc": datetime.now(timezone.utc).isoformat(),
            "disclaimer": "No experimental features or chemical identifications are represented.",
        },
        "stats": {
            "features": graph.number_of_nodes(),
            "edges": graph.number_of_edges(),
            "connected_components": nx.number_connected_components(graph),
            "annotated_candidates": sum(1 for _, data in graph.nodes(data=True) if data["annotated"]),
        },
        "nodes": nodes,
        "edges": edges,
    }
