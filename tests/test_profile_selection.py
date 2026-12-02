"""Browser profile discovery, explicit selection and backward-compatible exports."""
import json
import os
from pathlib import Path

import pytest
from fastapi.testclient import TestClient
from app import main
from app.spectral import CENTERED_PROFILE as CENTERED, FIXED_BIN_PROFILE as FIXED, preprocessing_config
from app.score_dataset import score_dataset
from app.experimental_network import build_experimental_network
from test_experimental_network import fixture_dataset

client = TestClient(main.app)
CATALOG = '/api/experimental/profiles'
NETWORK = '/api/experimental/network'


@pytest.fixture
def artifacts(tmp_path, monkeypatch):
    monkeypatch.setattr(main, 'DATA_ROOT', tmp_path)
    monkeypatch.delenv('WOOSTER_NETWORK_FILE', raising=False)
    d = fixture_dataset()
    paths = main.profile_paths()
    for profile, path in paths.items():
        graph = build_experimental_network(d, score_dataset(d, preprocessing_config(profile), min_matched_peaks=2),
                                           top_k=1 if profile == CENTERED else 10)
        if profile == CENTERED:  # old saved graph with no version field
            graph['metadata'].pop('preprocessing_profile')
            graph['metadata']['scoring_parameters'].pop('preprocessing_profile')
        path.write_text(json.dumps(graph))
    return paths


def test_catalog_prefers_fixed_without_changing_legacy_api(artifacts):
    c = client.get(CATALOG).json()
    assert c['default_profile'] == FIXED
    assert {p['id'] for p in c['profiles'] if p['available']} == {CENTERED, FIXED}
    assert str(artifacts[FIXED]) not in json.dumps(c)
    assert client.get(NETWORK).json()['stats']['edges'] == 1
    assert client.get(NETWORK, params={'profile': FIXED}).json()['stats']['edges'] == 3


@pytest.mark.parametrize('profile', [CENTERED, FIXED])
def test_filter_export_match_and_preserve_artifacts(artifacts, profile):
    before = {p: path.read_bytes() for p, path in artifacts.items()}
    params = {'profile': profile, 'min_similarity': .95}
    response = client.get(NETWORK, params=params)
    export = client.get(NETWORK + '/export', params=params)
    assert response.status_code == export.status_code == 200
    assert export.json() == response.json()
    assert profile in export.headers['content-disposition']
    assert response.json()['metadata']['min_similarity'] == .95
    assert response.json()['stats']['features'] == 4
    assert before == {p: path.read_bytes() for p, path in artifacts.items()}
    assert client.get(NETWORK, params={'profile': profile, 'min_similarity': .6}).status_code == 422


def test_missing_profile_never_falls_back(artifacts):
    artifacts[FIXED].unlink()
    c = client.get(CATALOG).json()
    assert c['default_profile'] == CENTERED
    assert not next(p for p in c['profiles'] if p['id'] == FIXED)['available']
    for route in (NETWORK, NETWORK + '/export'):
        assert client.get(route, params={'profile': FIXED}).status_code == 404
    artifacts[CENTERED].unlink()
    assert client.get(CATALOG).json()['default_profile'] is None
    assert not client.get('/api/health').json()['experimental_available']
    assert client.get('/api/network').json()['metadata']['data_kind'] == 'synthetic'


def test_fixed_only(artifacts):
    artifacts[CENTERED].unlink()
    assert client.get(CATALOG).json()['default_profile'] == FIXED
    assert client.get('/api/health').json()['experimental_available']
    assert client.get(NETWORK, params={'profile': FIXED}).status_code == 200


@pytest.mark.parametrize('profile', ['../../other.json', 'unknown', '/tmp/graph.json'])
def test_reject_unlisted_profiles(artifacts, profile):
    for route in (NETWORK, NETWORK + '/export'):
        assert client.get(route, params={'profile': profile}).status_code == 422


def test_reject_mislabeled_or_corrupt_artifacts(artifacts):
    artifacts[FIXED].write_bytes(artifacts[CENTERED].read_bytes())
    assert client.get(NETWORK, params={'profile': FIXED}).status_code == 503
    artifacts[FIXED].write_text('{invalid')
    assert client.get(NETWORK, params={'profile': FIXED}).status_code == 503
    assert client.get(NETWORK, params={'profile': CENTERED}).status_code == 200


def test_configured_override_and_missing_override(artifacts, monkeypatch, tmp_path):
    monkeypatch.setenv('WOOSTER_NETWORK_FILE', str(artifacts[FIXED]))
    assert client.get(CATALOG).json()['default_profile'] == 'configured'
    assert client.get(NETWORK).json() == client.get(NETWORK, params={'profile': 'configured'}).json()
    assert client.get(NETWORK, params={'profile': CENTERED}).json()['stats']['edges'] == 1
    monkeypatch.setenv('WOOSTER_NETWORK_FILE', str(tmp_path/'missing.json'))
    assert client.get(CATALOG).json()['default_profile'] == 'configured'
    assert client.get(NETWORK, params={'profile': 'configured'}).status_code == 404


def test_unconfigured_alias(artifacts):
    assert client.get(NETWORK, params={'profile': 'configured'}).status_code == 404


def test_real_saved_profiles(monkeypatch):
    root = os.environ.get('WOOSTER_TEST_DATA')
    if not root:
        pytest.skip('set WOOSTER_TEST_DATA to verify both saved profile artifacts')
    monkeypatch.setattr(main, 'DATA_ROOT', Path(root))
    monkeypatch.delenv('WOOSTER_NETWORK_FILE', raising=False)
    assert client.get(CATALOG).json()['default_profile'] == FIXED
    for profile, edges, components in [(CENTERED, 181, 3134), (FIXED, 330, 3081)]:
        response = client.get(NETWORK, params={'profile': profile})
        assert response.status_code == 200, response.text
        graph = response.json()
        assert (graph['stats']['features'], graph['stats']['edges'], graph['stats']['connected_components']) == (3247, edges, components)
        assert client.get(NETWORK+'/export', params={'profile': profile}).json() == graph
