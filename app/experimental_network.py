"""Build an experimental graph from independently scored candidate edges.

Graph filtering is deterministic and separate from spectral comparison. The
optional benchmark never participates in network construction.
"""
from __future__ import annotations

import argparse
from dataclasses import asdict
import hashlib
import json
import math
from pathlib import Path
from time import perf_counter

import networkx as nx

from app.importers.msdial import load_dataset
from app.models import Dataset
from app.spectral import ALGORITHM_VERSION, ScoringConfig, parse_preprocessing, preprocessing_profile

GRAPH_VERSION = 'wooster-mutual-top-k-v1'


def pair_key(a: str, b: str) -> tuple[str, str]:
    return tuple(sorted((a, b)))


def validate_candidates(dataset: Dataset, candidates: dict) -> dict:
    """Reject stale artifacts, invalid endpoints and inconsistent match evidence.

    This checks integrity, not independent recalculation of cosine scores.
    """
    if candidates['algorithm'] != ALGORITHM_VERSION:
        raise ValueError('unsupported candidate algorithm')
    if candidates['provenance'] != dataset.provenance:
        raise ValueError('candidate provenance does not match imported dataset')
    params = candidates['parameters']
    parse_preprocessing(params)
    scoring = ScoringConfig(**params['scoring'])
    floor = params['score_strictly_greater_than']
    minimum = params['minimum_matches_inclusive']
    if not isinstance(floor, (int, float)) or not 0 <= floor <= 1 or type(minimum) is not int or minimum < 1:
        raise ValueError('invalid candidate thresholds')
    stats = candidates['statistics']
    if stats['features'] != len(dataset.features) or stats['input_spectra'] != len(dataset.spectra) or stats['candidate_edges'] != len(candidates['edges']):
        raise ValueError('candidate statistics do not match dataset or edge count')
    result = {}
    for edge in candidates['edges']:
        a, b = edge['source'], edge['target']
        if a >= b or a not in dataset.spectra or b not in dataset.spectra:
            raise ValueError('invalid candidate endpoints (canonical distinct spectrum IDs required)')
        if (a, b) in result:
            raise ValueError('duplicate candidate edge')
        sa, sb = dataset.spectra[a], dataset.spectra[b]
        if (sa.charge > 0) != (sb.charge > 0):
            raise ValueError('opposite-polarity candidate edge')
        score, count = edge['cosine'], edge['matched_peaks']
        matches = edge['matches']
        if not isinstance(score, (int, float)) or not floor < score <= 1 or type(count) is not int or count < minimum or count != len(matches):
            raise ValueError('candidate score or match count violates thresholds')
        shifted = scoring.method == 'modified_cosine' and abs(sa.charge) == abs(sb.charge) == 1
        if edge['effective_method'] != ('modified_cosine' if shifted else 'cosine'):
            raise ValueError('invalid effective scoring method')
        used_a, used_b, contributions = set(), set(), []
        for match in matches:
            i, j = match['source_index'], match['target_index']
            if type(i) is not int or type(j) is not int or not 0 <= i < sa.peak_count or not 0 <= j < sb.peak_count or i in used_a or j in used_b:
                raise ValueError('invalid or repeated fragment index')
            used_a.add(i)
            used_b.add(j)
            if match['source_mz'] != sa.fragment_mz[i] or match['target_mz'] != sb.fragment_mz[j]:
                raise ValueError('fragment masses do not match original spectra')
            shift = match['shift_da']
            if shift != 0 and (not shifted or shift != sb.precursor_mz - sa.precursor_mz):
                raise ValueError('invalid fragment shift')
            error = sb.fragment_mz[j] - (sa.fragment_mz[i] + shift)
            if not math.isclose(error, match['mass_error_da'], rel_tol=0, abs_tol=1e-12) or abs(error) > scoring.fragment_tolerance_da + 1e-12:
                raise ValueError('invalid fragment mass error')
            c = match['contribution']
            if not math.isfinite(c) or not 0 < c <= 1:
                raise ValueError('invalid fragment score contribution')
            contributions.append(c)
        if not math.isclose(score, min(1., math.fsum(contributions)), rel_tol=0, abs_tol=1e-12):
            raise ValueError('score does not agree with fragment contributions')
        result[a, b] = edge
    return result


def mutual_top_k(graph: nx.Graph, k: int) -> None:
    """Rank once on the candidate graph; ties favor lexical feature IDs."""
    if type(k) is not int or k < 1:
        raise ValueError('top_k must be a positive integer')
    top = {n: set(sorted(graph[n], key=lambda v: (-graph[n][v]['score'], v))[:k]) for n in graph}
    graph.remove_edges_from([(a, b) for a, b in graph.edges if b not in top[a] or a not in top[b]])


def cap_components(graph: nx.Graph, maximum: int) -> None:
    """Remove the weakest edge of each oversized component, then recheck splits."""
    if type(maximum) is not int or maximum < 1:
        raise ValueError('max_component_size must be a positive integer')
    pending = [set(c) for c in nx.connected_components(graph) if len(c) > maximum]
    while pending:
        component = pending.pop()
        subgraph = graph.subgraph(component)
        a, b = min(subgraph.edges, key=lambda e: (graph[e[0]][e[1]]['score'], pair_key(*e)))
        graph.remove_edge(a, b)
        pending.extend(set(c) for c in nx.connected_components(subgraph) if len(c) > maximum)


def build_experimental_network(dataset: Dataset, candidates: dict, *, top_k: int = 10,
                               max_component_size: int = 100) -> dict:
    start = perf_counter()
    validated = validate_candidates(dataset, candidates)
    graph = nx.Graph()
    graph.add_nodes_from(sorted(dataset.features))
    for (a, b), edge in sorted(validated.items()):
        graph.add_edge(a, b, score=edge['cosine'])
    mutual_top_k(graph, top_k)
    after_top_k = graph.number_of_edges()
    cap_components(graph, max_component_size)
    components = sorted((sorted(c) for c in nx.connected_components(graph)), key=lambda c: (-len(c), c[0]))
    component_map = {fid: (i, len(c)) for i, c in enumerate(components, 1) for fid in c}
    nodes = []
    for fid in sorted(dataset.features):
        feature = dataset.features[fid]
        spectrum = dataset.spectra.get(fid)
        component, size = component_map[fid]
        nodes.append({'id': fid, 'mz': feature.mz, 'rt_min': feature.rt_min,
                      'polarity': feature.polarity, 'adduct': feature.adduct,
                      'annotation': feature.annotation, 'annotated': feature.annotation is not None,
                      'has_msms': spectrum is not None,
                      'charge': spectrum.charge if spectrum else None,
                      'raw_peak_count': spectrum.peak_count if spectrum else 0,
                      'degree': graph.degree(fid), 'component_id': component, 'component_size': size,
                      'network_status': 'connected' if size > 1 else ('spectral_isolate' if spectrum else 'no_msms'),
                      'abundances': feature.abundances, 'feature_metadata': feature.metadata})
    edges = []
    for a, b in sorted(pair_key(a, b) for a, b in graph.edges):
        edge = validated[a, b]
        edges.append({'id': f'{a}--{b}', **edge, 'score': edge['cosine'],
                      'precursor_delta_mz': dataset.spectra[b].precursor_mz - dataset.spectra[a].precursor_mz})
    floor = candidates['parameters']['score_strictly_greater_than']
    return {'metadata': {'dataset': dataset.provenance['table']['filename'], 'data_kind': 'experimental',
                         'experimental': True, 'score_kind': candidates['parameters']['scoring']['method'],
                         'min_similarity': floor, 'candidate_score_floor_exclusive': floor,
                         'algorithm': candidates['algorithm'], 'graph_algorithm': GRAPH_VERSION,
                         'provenance': dataset.provenance, 'scoring_parameters': candidates['parameters'],
                         'preprocessing_profile': preprocessing_profile(parse_preprocessing(candidates['parameters'])),
                         'graph_parameters': {'mutual_top_k': top_k, 'max_component_size': max_component_size,
                                              'tie_break': 'lexical feature ID; weakest edge then canonical ID pair'},
                         'samples': [asdict(s) for s in dataset.samples],
                         'disclaimer': 'Experimental spectral relationships; candidate annotations are not confirmed identifications. GNPS parity not established.'},
            'stats': {'features': len(nodes), 'features_with_msms': len(dataset.spectra),
                      'features_without_msms': len(nodes)-len(dataset.spectra),
                      'candidate_edges': len(validated), 'after_mutual_top_k': after_top_k,
                      'removed_by_top_k': len(validated)-after_top_k,
                      'removed_by_component_cap': after_top_k-len(edges),
                      'edges': len(edges), 'connected_components': len(components),
                      'nontrivial_components': sum(len(c)>1 for c in components),
                      'largest_component': max(map(len, components), default=0),
                      'maximum_degree': max((d for _,d in graph.degree), default=0),
                      'connected_nodes': sum(n['network_status']=='connected' for n in nodes),
                      'isolated_nodes': sum(n['degree']==0 for n in nodes),
                      'spectral_isolates': sum(n['network_status']=='spectral_isolate' for n in nodes),
                      'annotated_candidates': sum(n['annotated'] for n in nodes)},
            'nodes': nodes, 'edges': edges,
            'timing_seconds': {'graph_construction': perf_counter()-start}}


def compare_network(payload: dict, benchmark: dict) -> dict:
    """Graph agreement with reference, not chemical ground truth."""
    if {n['id'] for n in payload['nodes']} != {n['id'] for n in benchmark['nodes']}:
        raise ValueError('benchmark node identifiers do not match')
    local = {pair_key(e['source'], e['target']): e['score'] for e in payload['edges']}
    ref = {pair_key(e['source'], e['target']): e['cosine'] for e in benchmark['edges'] if e['source'] != e['target']}
    shared = sorted(local.keys() & ref.keys())
    union = local.keys() | ref.keys()
    return {'task_id': benchmark['task_id'], 'reference_edges': len(ref), 'wooster_edges': len(local),
            'shared_edges': len(shared), 'wooster_only_edges': len(local)-len(shared),
            'gnps_only_edges': len(ref)-len(shared),
            'edge_precision_relative_to_gnps': len(shared)/len(local) if local else None,
            'edge_recall_relative_to_gnps': len(shared)/len(ref) if ref else None,
            'jaccard': len(shared)/len(union) if union else None,
            'shared_edge_score_mae': math.fsum(abs(local[k]-ref[k]) for k in shared)/len(shared) if shared else None,
            'note': 'Reference agreement only; not chemical accuracy. Reference self-loops excluded.'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('table', 'mgf', 'candidates', 'output'):
        parser.add_argument('--'+name, required=True, type=Path)
    parser.add_argument('--benchmark', type=Path)
    parser.add_argument('--top-k', type=int, default=10)
    parser.add_argument('--max-component-size', type=int, default=100)
    args = parser.parse_args()
    try:
        if args.output.resolve() in {p.resolve() for p in (args.table, args.mgf, args.candidates, args.benchmark) if p is not None}:
            raise ValueError('output must not overwrite inputs')
        dataset = load_dataset(args.table, args.mgf)
        raw = args.candidates.read_bytes()
        payload = build_experimental_network(dataset, json.loads(raw), top_k=args.top_k, max_component_size=args.max_component_size)
        payload['metadata']['candidate_artifact_sha256'] = hashlib.sha256(raw).hexdigest()
        if args.benchmark:
            reference = json.loads(args.benchmark.read_text())
            normalized_hash = hashlib.sha256(args.table.read_bytes().replace(b'\r\n',b'\n')).hexdigest()
            if normalized_hash != reference['inputs']['feature_table_sha256_lf_normalized']:
                raise ValueError('benchmark feature table does not match dataset')
            payload['benchmark_comparison'] = compare_network(payload, reference)
        args.output.parent.mkdir(parents=True, exist_ok=True)
        tmp = args.output.with_name(args.output.name+'.tmp')
        tmp.write_text(json.dumps(payload, indent=2, allow_nan=False)+'\n')
        tmp.replace(args.output)
        print(json.dumps({k:v for k,v in payload.items() if k not in ('nodes','edges','metadata')}, indent=2))
    except (OSError, ValueError, KeyError, TypeError) as exc:
        parser.exit(2, f'Graph construction failed: {exc}\n')


if __name__ == '__main__':
    main()
