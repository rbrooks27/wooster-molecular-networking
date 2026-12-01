"""Controlled spectral checks plus optional real-data regression."""
from array import array
from math import sqrt
import json
import os
from pathlib import Path
import random

import pytest

from app.models import Spectrum, Dataset
from app.spectral import PreprocessingConfig, ScoringConfig, preprocess, compare
from app.score_dataset import score_dataset, benchmark_candidates
from app.importers.msdial import load_dataset


def spectrum(fid, peaks, precursor=400., charge=1):
    return Spectrum(fid, precursor, 1., charge, '[M+H]+', array('d', [p[0] for p in peaks]), array('d', [p[1] for p in peaks]))


def pair(a, b, method='cosine', tolerance=.05):
    return compare(preprocess(a), preprocess(b), ScoringConfig(tolerance, method))


def test_identical_spectra_and_scale_invariance():
    a = spectrum('1', [(100,4),(120,9)])
    b = spectrum('2', [(100,40),(120,90)])
    r = pair(a,b)
    assert r.score == pytest.approx(1)
    assert r.matched_peaks == 2
    assert pair(b,a) == r


def test_unmatched_intensity_in_denominator():
    r = pair(spectrum('1',[(100,4),(120,9)]),spectrum('2',[(100,4),(150,9)]))
    assert r.score == pytest.approx(4/13)
    assert r.matched_peaks == 1


def test_no_match_and_empty_processed_spectrum():
    assert pair(spectrum('1',[(100,1)]),spectrum('2',[(200,1)])).score == 0
    assert pair(spectrum('1',[(400,1)]),spectrum('2',[(100,1)])).matched_peaks == 0


def test_shifted_alignment_and_charge_fallback():
    a = spectrum('1',[(100,4),(130,9)],precursor=400)
    b = spectrum('2',[(114,4),(144,9)],precursor=414)
    assert pair(a,b).score == 0
    r = pair(a,b,'modified_cosine')
    assert r.score == pytest.approx(1)
    assert all(m.shift_da == 14 for m in r.matches)
    c = spectrum('3',[(114,4),(144,9)],precursor=414,charge=2)
    r = pair(a,c,'modified_cosine')
    assert r.score == 0 and r.effective_method == 'cosine'


def test_one_to_one_and_no_double_counting():
    a = spectrum('1',[(100,1),(100.02,4)])
    b = spectrum('2',[(100.01,1)])
    r = pair(a,b,'modified_cosine')
    assert r.matched_peaks == 1
    assert r.matches[0].source_index == 1
    assert r.score == pytest.approx(2/sqrt(5))


def test_tolerance_boundary():
    a = spectrum('1',[(100,1)])
    assert pair(a,spectrum('2',[(100.05,1)])).score == pytest.approx(1)
    assert pair(a,spectrum('2',[(100.051,1)])).score == 0


def test_preprocessing_precursor_exclusion_and_raw_immutability():
    s = spectrum('1',[(100,0),(200,2),(383,10),(400,20),(417,30),(418,3)])
    p = preprocess(s)
    assert p.mz == (200,418)
    assert p.raw_indices == (1,5)
    assert list(s.fragment_mz) == [100,200,383,400,417,418]
    assert sum(w*w for w in p.weights) == pytest.approx(1)


def test_window_filter_matches_brute_force():
    rng = random.Random(12345)
    config = PreprocessingConfig(window_half_width_da=10,window_top_peaks=3)
    for _ in range(40):
        masses = sorted(rng.randint(10,350) for _ in range(100))
        intensities = [rng.randint(1,10) for _ in masses]
        s = spectrum('1',list(zip(masses,intensities)))
        expected = tuple(i for i,m in enumerate(masses) if sum(abs(m-n)<=10 and (intensities[j],-j)>(intensities[i],-i) for j,n in enumerate(masses))<3)
        assert preprocess(s,config).raw_indices == expected


@pytest.mark.parametrize('kwargs',[{'window_top_peaks':0},{'window_half_width_da':0},{'min_peak_intensity':float('nan')},{'intensity_power':2}])
def test_invalid_preprocessing_parameters(kwargs):
    with pytest.raises(ValueError):
        PreprocessingConfig(**kwargs)


def test_reject_incompatible_comparisons():
    a = preprocess(spectrum('1',[(100,1)]))
    with pytest.raises(ValueError,match='self'):
        compare(a,a)
    with pytest.raises(ValueError,match='opposite'):
        compare(a,preprocess(spectrum('2',[(100,1)],charge=-1)))
    with pytest.raises(ValueError,match='different preprocessing'):
        compare(a,preprocess(spectrum('2',[(100,1)]),PreprocessingConfig(intensity_power=1)))


def test_candidate_cutoff_and_benchmark():
    a = spectrum('1',[(100,1),(120,1)])
    b = spectrum('2',[(100,1),(120,1)])
    dataset = Dataset({}, {'2':b,'1':a}, (), {})
    result = score_dataset(dataset,min_matched_peaks=2)
    assert len(result['edges']) == 1
    assert score_dataset(dataset,min_matched_peaks=3)['edges'] == []
    ref = {'edges':[{'source':'2','target':'1','cosine':1.0}]}
    assert benchmark_candidates(result,ref)['reference_edge_coverage'] == 1


def test_real_scoring_regression():
    root = os.environ.get('WOOSTER_TEST_DATA')
    if not root:
        pytest.skip('set WOOSTER_TEST_DATA for real scoring regression')
    root = Path(root)
    d = load_dataset(root/'GnpsTable_0_202611191518.txt',root/'GnpsMgf_0_202611191518.mgf')
    r = score_dataset(d)
    assert r['statistics']['input_spectra'] == 584
    assert r['statistics']['retained_peaks'] == 8290
    assert r['statistics']['compared_pairs'] == 170236
    assert r['statistics']['candidate_edges'] == 184
    assert all(0.7 < e['cosine'] <= 1 and e['matched_peaks'] >= 6 for e in r['edges'])
    assert all(len({m['source_index'] for m in e['matches']}) == len(e['matches']) == len({m['target_index'] for m in e['matches']}) for e in r['edges'])
    ref = json.loads((root/'gnps_b894e53d_benchmark.json').read_text())
    assert benchmark_candidates(r,ref)['shared_edges'] == 163
