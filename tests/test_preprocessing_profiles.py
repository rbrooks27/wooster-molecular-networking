"""Versioned preprocessing presets and backwards-compatible graph artifacts."""
from dataclasses import asdict, replace
from copy import deepcopy
import json
import os
from pathlib import Path

import pytest
from fastapi.testclient import TestClient
from app.spectral import (CENTERED_PROFILE, FIXED_BIN_PROFILE, PreprocessingConfig,
                          FixedBinPreprocessingConfig, preprocessing_config,
                          parse_preprocessing, preprocess, compare)
from app.score_dataset import score_dataset
from app.experimental_network import build_experimental_network, compare_network
from app.importers.msdial import load_dataset
from app.main import app
from test_spectral import spectrum
from test_experimental_network import fixture_dataset
from app.window_validation import fixed_bin_spectrum


def test_named_presets_and_round_trip():
    for profile, cls in [(CENTERED_PROFILE, PreprocessingConfig), (FIXED_BIN_PROFILE, FixedBinPreprocessingConfig)]:
        config = preprocessing_config(profile)
        assert config == cls()
        assert parse_preprocessing({'preprocessing_profile': profile, 'preprocessing': asdict(config)}) == config
    assert preprocessing_config() == PreprocessingConfig()
    assert parse_preprocessing({'preprocessing': asdict(PreprocessingConfig())}) == PreprocessingConfig()
    with pytest.raises(ValueError, match='unknown'):
        preprocessing_config('unknown')


def test_fixed_bin_profile_matches_diagnostic_and_preserves_raw_indices():
    s = spectrum('1', [(48,2),(49,2),(50,3),(51,4),(80,5),(100,50),(120,50),(121,4)], precursor=100)
    config = preprocessing_config(FIXED_BIN_PROFILE)
    p = preprocess(s, config)
    assert p == fixed_bin_spectrum(s)
    assert p.raw_indices == (0,1,2,3,7)
    assert list(s.fragment_mz) == [48,49,50,51,80,100,120,121]
    assert sum(w*w for w in p.weights) == pytest.approx(1)


def test_fixed_bin_no_refill_and_zero_intensity():
    s = spectrum('1', [(75,5),(85,9),(90,10),(150,0)], precursor=100)
    p = preprocess(s, replace(FixedBinPreprocessingConfig(), window_top_peaks=1))
    assert p.raw_indices == ()
    p = preprocess(s, replace(FixedBinPreprocessingConfig(), window_top_peaks=1, window_first=False))
    assert p.raw_indices == (0,)


def test_cross_profile_comparison_is_rejected():
    a = preprocess(spectrum('1', [(100,1)]))
    b = preprocess(spectrum('2', [(100,1)]), preprocessing_config(FIXED_BIN_PROFILE))
    with pytest.raises(ValueError, match='different preprocessing'):
        compare(a,b)


@pytest.mark.parametrize('peaks', [[(100,-1)],[(100,float('nan'))],[(100,1),(99,1)]])
def test_fixed_bin_rejects_invalid_peaks(peaks):
    with pytest.raises(ValueError, match='fragment peak'):
        preprocess(spectrum('1',peaks), FixedBinPreprocessingConfig())


def test_legacy_artifact_and_profile_metadata():
    d = fixture_dataset()
    candidates = score_dataset(d, min_matched_peaks=2)
    assert candidates['parameters']['preprocessing_profile'] == CENTERED_PROFILE
    legacy = deepcopy(candidates)
    legacy['parameters'].pop('preprocessing_profile')
    graph = build_experimental_network(d, legacy)
    assert graph['metadata']['preprocessing_profile'] == CENTERED_PROFILE
    assert graph['edges'] == build_experimental_network(d, candidates)['edges']


@pytest.mark.parametrize('profile', ['unknown', CENTERED_PROFILE, None])
def test_reject_mislabeled_fixed_bin_artifact(profile):
    d = fixture_dataset()
    candidates = score_dataset(d, FixedBinPreprocessingConfig(), min_matched_peaks=2)
    candidates['parameters']['preprocessing_profile'] = profile
    with pytest.raises(ValueError, match='profile'):
        build_experimental_network(d, candidates)


def test_fixed_profile_flows_through_api_and_export(tmp_path, monkeypatch):
    d = fixture_dataset()
    candidates = score_dataset(d, FixedBinPreprocessingConfig(), min_matched_peaks=2)
    graph = build_experimental_network(d, candidates)
    path = tmp_path/'fixed.json'
    path.write_text(json.dumps(graph))
    monkeypatch.setenv('WOOSTER_NETWORK_FILE', str(path))
    client = TestClient(app)
    r = client.get('/api/experimental/network')
    assert r.status_code == 200
    assert r.json()['metadata']['preprocessing_profile'] == FIXED_BIN_PROFILE
    assert r.json()['metadata']['scoring_parameters']['preprocessing'] == asdict(FixedBinPreprocessingConfig())
    assert client.get('/api/experimental/network/export').json() == r.json()


def test_real_fixed_bin_profile():
    root = os.environ.get('WOOSTER_TEST_DATA')
    if not root:
        pytest.skip('set WOOSTER_TEST_DATA for fixed-bin calibration regression')
    root = Path(root)
    d = load_dataset(root/'GnpsTable_0_202611191518.txt', root/'GnpsMgf_0_202611191518.mgf')
    candidates = score_dataset(d, preprocessing_config(FIXED_BIN_PROFILE))
    assert candidates['statistics']['retained_peaks'] == 15465
    assert candidates['statistics']['candidate_edges'] == 348
    graph = build_experimental_network(d, candidates)
    reference = json.loads((root/'gnps_b894e53d_benchmark.json').read_text())
    agreement = compare_network(graph, reference)
    assert graph['stats']['edges'] == agreement['shared_edges'] == 330
    assert agreement['jaccard'] == 1
    assert agreement['shared_edge_score_mae'] == pytest.approx(2.3200179703605185e-05, abs=1e-10)
    assert graph['metadata']['preprocessing_profile'] == FIXED_BIN_PROFILE
