"""Validation diagnostics are independent of the production scoring path."""
from array import array
from copy import deepcopy
import json
import os
from pathlib import Path

import pytest

from app.importers.msdial import load_dataset
from app.models import Dataset, Spectrum
from app.spectral_validation import classify, evaluate, reference_edges


def spectrum(fid, peaks, charge=1):
    return Spectrum(fid, 500., 1., charge, '[M+H]+',
                    array('d', [p[0] for p in peaks]), array('d', [p[1] for p in peaks]))


def fixture_data():
    peaks = [(50+60*i, 1.) for i in range(6)]
    spectra = {fid:spectrum(fid,peaks) for fid in ('1','2','3')}
    spectra['5'] = spectrum('5',peaks,charge=-1)
    dataset = Dataset({str(i):None for i in range(1,6)},spectra,(),{})
    benchmark = {'nodes':[{'id':fid,'has_input_msms':fid in spectra} for fid in dataset.features],
                 'edges':[{'source':'2','target':'1','cosine':1.},
                          {'source':'3','target':'4','cosine':.8},
                          {'source':'1','target':'5','cosine':.8},
                          {'source':'4','target':'4','cosine':1.}]}
    return dataset, benchmark


@pytest.mark.parametrize('score,count,expected',[(.71,6,'pass'),(.7,6,'cosine_only'),(.71,5,'matched_peaks_only'),(.7,5,'both')])
def test_threshold_classification(score,count,expected):
    assert classify(score,count,6)==expected


def test_reference_only_and_full_scope():
    dataset, benchmark = fixture_data()
    a=evaluate(dataset,benchmark)
    b=evaluate(dataset,benchmark,all_pairs=True)
    x,y=a['scenarios'][0],b['scenarios'][0]
    assert x['classification_counts']==y['classification_counts']=={
        'pass':1,'matched_peaks_only':0,'cosine_only':0,'both':0,'missing_msms':1,'opposite_polarity':1}
    assert a['excluded_reference_self_loops']==1
    assert x['reference_pairs']==y['reference_pairs']
    assert x['reference_edge_coverage']==pytest.approx(1/3)
    assert 'candidate_edges' not in x
    assert y['candidate_edges']==3
    assert y['candidate_precision_relative_to_reference']==pytest.approx(1/3)
    assert y['candidate_jaccard']==pytest.approx(1/5)
    match=x['reference_pairs'][0]
    assert match['direct_matches']==6 and match['shifted_matches']==0
    assert len(match['matches'])==6
    assert len(a['scenarios'])==10
    assert len(a['preprocessing_profiles'])==5
    assert a['scenarios'][2]['lost_vs_baseline']==1
    assert list(dataset.spectra['1'].fragment_mz)==[50+60*i for i in range(6)]


@pytest.mark.parametrize('case,expected',[('nodes','identifiers'),('coverage','coverage'),('duplicate','duplicate'),('endpoint','endpoints'),('score','invalid')])
def test_invalid_reference(case,expected):
    d,b=fixture_data()
    b=deepcopy(b)
    if case=='nodes': b['nodes'].pop()
    elif case=='coverage': b['nodes'][0]['has_input_msms']=False
    elif case=='duplicate': b['edges'].append(dict(source='1',target='2',cosine=1.))
    elif case=='endpoint': b['edges'][0]['source']='9'
    else: b['edges'][0]['cosine']=float('nan')
    with pytest.raises(ValueError,match=expected): reference_edges(d,b)


def test_real_reference_diagnostics(monkeypatch):
    root=os.environ.get('WOOSTER_TEST_DATA')
    if not root: pytest.skip('set WOOSTER_TEST_DATA for real diagnostic regression')
    root=Path(root)
    d=load_dataset(root/'GnpsTable_0_202611191518.txt',root/'GnpsMgf_0_202611191518.mgf')
    b=json.loads((root/'gnps_b894e53d_benchmark.json').read_text())
    from app import spectral_validation as validation
    baseline_config=validation.configurations()[:1]
    monkeypatch.setattr(validation, "configurations", lambda: baseline_config)
    r=evaluate(d,b)
    baseline=r['scenarios'][0]
    assert baseline['reference_edges']==330 and baseline['compared_pairs']==330
    assert baseline['classification_counts']=={'pass':163,'matched_peaks_only':152,'cosine_only':2,'both':13,'missing_msms':0,'opposite_polarity':0}
    assert baseline['passing_reference_mae']==pytest.approx(.02773705315982748)
    assert len(r['scenarios'])==1
    assert len(r['preprocessing_profiles'][0]['spectra'])==211
    assert all(s['raw_peak_count'] >= len(s['retained_peaks']) for s in r['preprocessing_profiles'][0]['spectra'])
    assert all(sum(x['classification_counts'].values())==330 for x in r['scenarios'])
