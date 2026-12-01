"""Read a locally generated experimental graph; filter the saved graph, never rescore."""
from functools import lru_cache
from pathlib import Path
from copy import deepcopy
import json
import math

import networkx as nx


def _finite(value):
    return type(value) in (int, float) and math.isfinite(value)


@lru_cache(maxsize=2)
def _read_graph(path: Path, signature: tuple) -> dict:
    # Signature is a cache key; graph builder replaces files atomically.
    with path.open(encoding='utf-8') as stream:
        payload = json.load(stream, parse_constant=lambda v: _reject_constant(v))
    meta = payload['metadata']
    if meta['experimental'] is not True or meta['data_kind'] != 'experimental':
        raise ValueError('not an experimental network')
    floor = meta['candidate_score_floor_exclusive']
    if not _finite(floor) or not 0 <= floor <= 1:
        raise ValueError('invalid candidate floor')
    nodes, edges = payload['nodes'], payload['edges']
    if not isinstance(nodes, list) or not isinstance(edges, list):
        raise ValueError('invalid graph arrays')
    ids = {}
    for n in nodes:
        fid = n['id']
        if not isinstance(fid, str) or not fid or fid in ids or type(n['has_msms']) is not bool or type(n['annotated']) is not bool:
            raise ValueError('invalid or duplicate feature ID')
        if not _finite(n['mz']) or n['mz'] <= 0 or not _finite(n['rt_min']) or n['rt_min'] < 0:
            raise ValueError('invalid feature measurements')
        ids[fid] = n
    pairs, edge_ids = set(), set(ids)
    for e in edges:
        a, b = e['source'], e['target']
        pair = tuple(sorted((a, b)))
        if a == b or a not in ids or b not in ids or pair in pairs or not ids[a]['has_msms'] or not ids[b]['has_msms']:
            raise ValueError('invalid edge endpoints')
        if not isinstance(e['id'], str) or not e['id'] or e['id'] in edge_ids:
            raise ValueError('duplicate or invalid edge ID')
        if (not _finite(e['score']) or not floor < e['score'] <= 1 or e['cosine'] != e['score']
                or type(e['matched_peaks']) is not int or e['matched_peaks'] != len(e['matches'])):
            raise ValueError('invalid edge evidence')
        pairs.add(pair)
        edge_ids.add(e['id'])
    if payload['stats']['features'] != len(nodes) or payload['stats']['edges'] != len(edges):
        raise ValueError('graph counts disagree')
    return payload


def _reject_constant(value):
    raise ValueError(f'nonfinite JSON constant: {value}')


def load_graph(path: Path) -> dict:
    path = path.resolve()
    st = path.stat()
    return _read_graph(path, (st.st_ino, st.st_mtime_ns, st.st_size))


def filter_graph(payload: dict, threshold: float | None = None) -> dict:
    """Retain all feature records; recompute view statistics after edge filtering."""
    floor = payload['metadata']['candidate_score_floor_exclusive']
    threshold = floor if threshold is None else threshold
    if not _finite(threshold) or not floor <= threshold <= 1:
        raise ValueError(f'min_similarity must be between {floor} and 1 for this saved graph; lower thresholds require rescoring')
    result = deepcopy(payload)
    result['edges'] = [e for e in result['edges'] if e['score'] >= threshold]
    graph = nx.Graph()
    graph.add_nodes_from(n['id'] for n in result['nodes'])
    graph.add_edges_from((e['source'], e['target']) for e in result['edges'])
    components = sorted((sorted(c) for c in nx.connected_components(graph)), key=lambda c: (-len(c), c[0]))
    membership = {fid: (i, len(c)) for i, c in enumerate(components, 1) for fid in c}
    for n in result['nodes']:
        fid = n['id']
        n['degree'] = graph.degree(fid)
        n['component_id'], n['component_size'] = membership[fid]
        n['network_status'] = 'connected' if n['degree'] else ('spectral_isolate' if n['has_msms'] else 'no_msms')
    nodes = result['nodes']
    result['build_stats'] = deepcopy(payload['stats'])
    result['stats'].update(
        features=len(nodes), edges=graph.number_of_edges(),
        features_with_msms=sum(n['has_msms'] for n in nodes),
        features_without_msms=sum(not n['has_msms'] for n in nodes),
        annotated_candidates=sum(n['annotated'] for n in nodes),
        connected_components=len(components), nontrivial_components=sum(len(c)>1 for c in components),
        largest_component=max(map(len,components),default=0), maximum_degree=max((d for _,d in graph.degree),default=0),
        connected_nodes=sum(n['degree']>0 for n in nodes), isolated_nodes=sum(n['degree']==0 for n in nodes),
        spectral_isolates=sum(n['network_status']=='spectral_isolate' for n in nodes))
    result['metadata'].update(min_similarity=threshold, view_filter='Retained edges at or above threshold; no rescoring or re-ranking',
                              benchmark_scope='Original built network, not the filtered view')
    return result
