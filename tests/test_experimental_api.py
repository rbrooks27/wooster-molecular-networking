"""Experimental view API and export contract; original demo stays independent."""
import json
import os
from pathlib import Path

import pytest
from fastapi.testclient import TestClient
from app.main import app
from test_experimental_network import candidates_and_dataset
from app.experimental_network import build_experimental_network

client = TestClient(app)

@pytest.fixture
def graph_file(tmp_path, monkeypatch):
    candidates, dataset = candidates_and_dataset()
    graph = build_experimental_network(dataset, candidates)
    path = tmp_path / 'graph.json'
    path.write_text(json.dumps(graph))
    monkeypatch.setenv('WOOSTER_NETWORK_FILE',str(path))
    return path


def test_experimental_default_and_demo(graph_file):
    assert client.get('/api/health').json()['experimental_available']
    p = client.get('/api/experimental/network').json()
    assert p['metadata']['experimental'] and p['stats']['features']==4 and p['stats']['edges']==3
    assert p['nodes'][-1]['network_status']=='no_msms'
    assert client.get('/api/network').json()['metadata']['data_kind']=='synthetic'


def test_filter_preserves_features_and_recomputes_statistics(graph_file):
    raw=json.loads(graph_file.read_text()); raw['edges'][0]['score']=raw['edges'][0]['cosine']=.8
    graph_file.write_text(json.dumps(raw))
    p=client.get('/api/experimental/network?min_similarity=.9').json()
    assert p['stats']['edges']==2 and p['stats']['features']==4
    assert p['build_stats']['edges']==3 and p['stats']['connected_components']==2
    assert sum(n['degree'] for n in p['nodes'])==4
    assert len(json.loads(graph_file.read_text())['edges'])==3


def test_below_saved_floor_rejected(graph_file):
    assert client.get('/api/experimental/network?min_similarity=.5').status_code==422
    assert client.get('/api/experimental/network?min_similarity=1.1').status_code==422


def test_export_matches_view(graph_file):
    route='/api/experimental/network'
    r=client.get(route+'/export?min_similarity=.9')
    assert r.status_code==200 and 'attachment' in r.headers['content-disposition']
    assert r.json()==client.get(route+'?min_similarity=.9').json()
    assert r.json()['metadata']['provenance']['table']['sha256']=='fixture'


def test_missing_artifact_no_silent_fallback(tmp_path,monkeypatch):
    monkeypatch.setenv('WOOSTER_NETWORK_FILE',str(tmp_path/'missing.json'))
    assert not client.get('/api/health').json()['experimental_available']
    assert client.get('/api/experimental/network').status_code==404


def test_invalid_artifact_rejected_and_cache_invalidated(graph_file):
    assert client.get('/api/experimental/network').status_code==200
    graph_file.write_text('{broken')
    assert client.get('/api/experimental/network').status_code==503


def test_invalid_endpoints_rejected(graph_file):
    raw=json.loads(graph_file.read_text()); raw['edges'][0]['target']='4'
    graph_file.write_text(json.dumps(raw))
    assert client.get('/api/experimental/network').status_code==503


def test_real_saved_graph(monkeypatch):
    if not os.environ.get('WOOSTER_TEST_DATA'):
        pytest.skip('set WOOSTER_TEST_DATA for experimental integration test')
    path=Path(os.environ['WOOSTER_TEST_DATA'])/'experimental_network.json'
    assert path.is_file(), 'build experimental_network.json first'
    monkeypatch.setenv('WOOSTER_NETWORK_FILE',str(path))
    p=client.get('/api/experimental/network').json()
    assert (p['stats']['features'],p['stats']['edges'],p['stats']['connected_nodes'])==(3247,181,162)
    assert p['stats']['features_without_msms']==2663
    assert p['benchmark_comparison']['shared_edges']==163
    assert p['metadata']['benchmark_scope']=='Original built network, not the filtered view'
    high=client.get('/api/experimental/network?min_similarity=.95').json()
    assert len(high['nodes'])==3247 and 0<=len(high['edges'])<181
    assert sum(n['degree'] for n in high['nodes'])==2*len(high['edges'])
