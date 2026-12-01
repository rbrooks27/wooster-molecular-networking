"""Graph filtering, provenance, evidence integrity and real-data checks."""
from array import array
from copy import deepcopy
import json
import os
from pathlib import Path

import networkx as nx
import pytest

from app.experimental_network import build_experimental_network, cap_components, compare_network, mutual_top_k
from app.importers.msdial import load_dataset
from app.models import Dataset, Feature, Spectrum
from app.score_dataset import score_dataset


def fixture_dataset():
    features = {i: Feature(i, 400., 1., '+', '[M+H]+', 'candidate' if i=='1' else None,
                           i!='4', {}, {}) for i in ('1','2','3','4')}
    spectra = {i: Spectrum(i, 400., 1., 1, '[M+H]+', array('d', [100,120]),
                           array('d', [4,9])) for i in ('1','2','3')}
    return Dataset(features, spectra, (), {'table': {'filename': 'fixture.txt', 'sha256': 'fixture'}, 'mgf': {'sha256': 'fixture'}})


def candidates_and_dataset():
    dataset = fixture_dataset()
    return score_dataset(dataset, min_matched_peaks=2), dataset


def test_build_preserves_all_nodes_and_evidence():
    candidates, dataset = candidates_and_dataset()
    payload = build_experimental_network(dataset, candidates)
    assert payload['metadata']['experimental'] is True
    assert payload['stats']['features'] == 4
    assert payload['stats']['edges'] == 3
    assert payload['stats']['connected_components'] == 2
    assert payload['stats']['nontrivial_components'] == 1
    assert payload['stats']['annotated_candidates'] == 1
    assert payload['nodes'][-1]['network_status'] == 'no_msms'
    assert payload['nodes'][-1]['degree'] == 0
    assert payload['edges'][0]['matches'] == candidates['edges'][0]['matches']
    assert payload['edges'][0]['score'] == candidates['edges'][0]['cosine']
    assert payload['metadata']['provenance'] == dataset.provenance
    json.dumps(payload, allow_nan=False)


def test_mutual_top_k_ties_and_isolates():
    g = nx.Graph()
    g.add_weighted_edges_from([('1','2',.9),('1','3',.9),('2','3',.8)], weight='score')
    mutual_top_k(g,1)
    assert set(g.edges) == {('1','2')}
    assert set(g.nodes) == {'1','2','3'}
    assert g.degree('3') == 0


def test_component_cap_removes_weakest_and_rechecks():
    g = nx.Graph()
    g.add_weighted_edges_from([('1','2',.9),('2','3',.8),('3','4',.9),('1','3',.7)], weight='score')
    cap_components(g,2)
    assert set(g.edges) == {('1','2'),('3','4')}
    assert sorted(map(len,nx.connected_components(g))) == [2,2]
    cap_components(g,1)
    assert g.number_of_edges() == 0 and g.number_of_nodes() == 4


def test_order_independence_and_spectral_isolates():
    candidates, dataset = candidates_and_dataset()
    a = build_experimental_network(dataset, candidates, top_k=1)
    candidates['edges'].reverse()
    b = build_experimental_network(dataset, candidates, top_k=1)
    for key in ('metadata','stats','nodes','edges'):
        assert a[key] == b[key]
    assert a['stats']['spectral_isolates'] == 1
    assert a['stats']['removed_by_top_k'] == 2


@pytest.mark.parametrize('case,expected', [
    ('hash','provenance'), ('duplicate','duplicate candidate'), ('self','invalid candidate endpoints'),
    ('missing','invalid candidate endpoints'), ('score','thresholds'), ('index','fragment index'),
    ('mass','fragment masses'), ('contribution','fragment contributions'),
])
def test_reject_invalid_candidate_artifacts(case, expected):
    original, dataset = candidates_and_dataset()
    c = deepcopy(original)
    edge = c['edges'][0]
    if case == 'hash': c['provenance']['mgf']['sha256'] = 'other'
    elif case == 'duplicate':
        c['edges'].append(deepcopy(edge))
        c['statistics']['candidate_edges'] += 1
    elif case == 'self': edge['target'] = edge['source']
    elif case == 'missing': edge['target'] = '4'
    elif case == 'score': edge['cosine'] = .2
    elif case == 'index': edge['matches'][0]['source_index'] = 99
    elif case == 'mass': edge['matches'][0]['source_mz'] = 999.
    elif case == 'contribution': edge['matches'][0]['contribution'] /= 2
    with pytest.raises(ValueError, match=expected):
        build_experimental_network(dataset,c)


def test_benchmark_excludes_loops_and_measures_agreement():
    candidates, dataset = candidates_and_dataset()
    payload = build_experimental_network(dataset,candidates,top_k=1)
    ref = {'task_id':'test','nodes':[{'id':n} for n in dataset.features], 'edges':[
        {'source':'2','target':'1','cosine':.9}, {'source':'2','target':'3','cosine':.8},
        {'source':'4','target':'4','cosine':1.}]}
    m = compare_network(payload,ref)
    assert m['reference_edges']==2 and m['shared_edges']==1
    assert m['edge_precision_relative_to_gnps']==1 and m['edge_recall_relative_to_gnps']==.5
    assert m['jaccard']==.5 and m['shared_edge_score_mae']==pytest.approx(.1)
    ref['nodes'].pop()
    with pytest.raises(ValueError,match='identifiers'):
        compare_network(payload,ref)


def test_real_graph_regression():
    if not os.environ.get('WOOSTER_TEST_DATA'):
        pytest.skip('set WOOSTER_TEST_DATA for experimental integration test')
    directory = Path(os.environ['WOOSTER_TEST_DATA'])
    dataset = load_dataset(directory/'GnpsTable_0_202611191518.txt',directory/'GnpsMgf_0_202611191518.mgf')
    # Recalculate rather than trusting a cached user-generated artifact.
    candidates = score_dataset(dataset)
    payload = build_experimental_network(dataset,candidates)
    stats = payload['stats']
    assert (stats['features'],stats['candidate_edges'],stats['edges']) == (3247,184,181)
    assert (stats['connected_components'],stats['nontrivial_components'],stats['largest_component']) == (3134,49,17)
    assert (stats['connected_nodes'],stats['spectral_isolates'],stats['features_without_msms']) == (162,422,2663)
    assert stats['maximum_degree']<=10
    benchmark = json.loads((directory/'gnps_b894e53d_benchmark.json').read_text())
    m = compare_network(payload,benchmark)
    assert (m['reference_edges'],m['shared_edges'],m['wooster_only_edges']) == (330,163,18)
