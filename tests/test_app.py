"""Basic correctness tests for the prototype network API."""

from fastapi.testclient import TestClient
from app.main import app
from app.network import build_network

client = TestClient(app)


def test_home_and_health():
    assert client.get('/').status_code == 200
    assert 'Molecular Network Explorer' in client.get('/').text
    assert client.get('/api/health').json()['mode'] == 'synthetic-demo'


def test_network_metadata_and_statistics():
    result = client.get('/api/network').json()
    assert result['metadata']['experimental'] is False
    assert result['metadata']['data_kind'] == 'synthetic'
    assert result['stats']['features'] == 9
    assert result['stats']['annotated_candidates'] == 3
    assert len(result['nodes']) == 9
    assert result['stats']['edges'] == len(result['edges'])


def test_filtering_is_monotonic_and_keeps_isolates():
    low = build_network(0.3)
    high = build_network(0.9)
    assert low['stats']['features'] == high['stats']['features'] == 9
    assert low['stats']['edges'] > high['stats']['edges']
    assert all(edge['score'] >= 0.9 for edge in high['edges'])


def test_invalid_threshold_is_rejected():
    assert client.get('/api/network?min_similarity=1.1').status_code == 422
    assert client.get('/api/network?min_similarity=-0.1').status_code == 422


def test_json_export_preserves_context():
    result = client.get('/api/network/export?min_similarity=0.85')
    assert result.status_code == 200
    assert 'attachment' in result.headers['content-disposition']
    data = result.json()
    assert data['metadata']['min_similarity'] == 0.85
    assert len(data['edges']) == 4
    assert data['metadata']['score_kind'].startswith('illustrative')

