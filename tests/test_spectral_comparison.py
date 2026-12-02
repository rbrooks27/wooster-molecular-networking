"""Comparison scores, provenance, graph membership, and browser-facing API contract."""
from copy import deepcopy
import json
import os
from pathlib import Path

import pytest
from fastapi.testclient import TestClient
from app import main
from app.importers.msdial import load_dataset
from app.score_dataset import score_dataset
from app.experimental_network import build_experimental_network
from app.spectral import CENTERED_PROFILE as CENTERED, FIXED_BIN_PROFILE as FIXED, preprocessing_config
from app.spectral_comparison import _cached_dataset
from test_msdial_import import inputs

client = TestClient(main.app)
COMPARE = '/api/experimental/compare'
NETWORK = '/api/experimental/network'


@pytest.fixture
def workspace(tmp_path, monkeypatch):
    monkeypatch.setattr(main, 'DATA_ROOT', tmp_path)
    monkeypatch.delenv('WOOSTER_NETWORK_FILE', raising=False)
    # Features 1–3 are identical (top-k drops two); 4 has no MS/MS;
    # 5 is disjoint; 6 is opposite polarity; 7 is removed by precursor filter;
    # 8 is doubly charged; 9 has shifted fragments only.
    records = [
        ('1', 400, '1+', '[M+H]+', [(100,4),(120,9)]),
        ('2', 400, '1+', '[M+H]+', [(100,4),(120,9)]),
        ('3', 400, '1+', '[M+H]+', [(100,4),(120,9)]),
        ('4', 400, '1+', '[M+H]+', []),
        ('5', 400, '1+', '[M+H]+', [(200,5),(230,8)]),
        ('6', 400, '1-', '[M-H]-', [(100,4),(120,9)]),
        ('7', 400, '1+', '[M+H]+', [(400,5)]),
        ('8', 400, '2+', '[M+2H]2+', [(100,4),(120,9)]),
        ('9', 450, '1+', '[M+H]+', [(150,4),(170,9)]),
    ]
    rows=[]; blocks=[]
    for fid, precursor, charge, adduct, peaks in records:
        rows.append([fid,'1.0',str(precursor),'Unknown',adduct,str(bool(peaks)), 'null', '', '0','99'])
        if peaks:
            blocks.append(f'BEGIN IONS\nSCANS={fid}\nPEPMASS={precursor}\nMSLEVEL=2\nCHARGE={charge}\nRTINMINUTES=1.0\nION={adduct}\n' + ''.join(f'{m} {i}\n' for m,i in peaks)+'END IONS\n')
    table, mgf = inputs(tmp_path, rows, ''.join(blocks))
    dataset = load_dataset(table, mgf)
    paths = main.profile_paths()
    for profile, path in paths.items():
        graph = build_experimental_network(dataset, score_dataset(dataset, preprocessing_config(profile), min_matched_peaks=2), top_k=1)
        if profile == CENTERED:
            graph['metadata'].pop('preprocessing_profile')
            graph['metadata']['scoring_parameters'].pop('preprocessing_profile')
        path.write_text(json.dumps(graph))
    _cached_dataset.cache_clear()
    yield paths, table, mgf
    _cached_dataset.cache_clear()


def request(a='1', b='2', profile=FIXED, **kwargs):
    return client.get(COMPARE, params={'a':a,'b':b,'profile':profile,**kwargs})


@pytest.mark.parametrize('profile', [CENTERED,FIXED])
def test_retained_pair_matches_saved_evidence(workspace, profile):
    paths, table, mgf = workspace
    before = {p: path.read_bytes() for p,path in paths.items()}
    graph = client.get(NETWORK, params={'profile':profile}).json()
    edge = next(e for e in graph['edges'] if {e['source'],e['target']}=={'1','2'})
    r = request(profile=profile, revision=graph['metadata']['comparison_revision'], include_raw=True)
    assert r.status_code == 200, r.text
    p = r.json()
    assert p['preprocessing_profile'] == profile
    assert p['network']['status']=='retained'
    assert p['results']['modified_cosine']['score']==edge['score']
    assert p['results']['modified_cosine']['matches']==edge['matches']
    assert p['a']['raw']['mz']==[100,120]
    assert p['a']['processed'][1]['relative_intensity']==100
    assert p['a']['processed'][1]['raw_index']==1
    assert p['provenance']==graph['metadata']['provenance']
    assert before == {p: path.read_bytes() for p,path in paths.items()}


def test_eligible_nonedge_is_scored_without_mutating_graph(workspace):
    p=request('1','3').json()
    assert p['network']['status']=='eligible_not_retained'
    assert p['network']['saved_edge_score'] is None
    assert p['results']['modified_cosine']['score']==pytest.approx(1.)
    assert 'raw' not in p['a']


def test_zero_matches_is_not_missing_msms(workspace):
    r=request('1','5'); assert r.status_code==200, r.text
    p=r.json(); assert p['network']['status']=='below_both'
    assert p['results']['modified_cosine']['score']==0
    assert p['results']['modified_cosine']['matched_peaks']==0


def test_shift_and_reversed_selection(workspace):
    forward=request('1','9').json(); reverse=request('9','1').json()
    assert forward['results']==reverse['results']
    assert forward['results']['cosine']['score']==0
    assert forward['results']['modified_cosine']['score']==pytest.approx(1.)
    assert {m['shift_da'] for m in forward['results']['modified_cosine']['matches']}=={50}
    assert reverse['a']['id']=='9' and reverse['b']['id']=='1'
    assert reverse['precursor_delta_b_minus_a_mz']==-50


def test_multicharge_fallback(workspace):
    p=request('1','8').json()
    assert p['results']['modified_cosine']['effective_method']=='cosine'
    assert p['results']['modified_cosine']['score']==p['results']['cosine']['score']


@pytest.mark.parametrize('a,b,code,message',[
    ('1','1',422,'distinct'),('1','4',422,'no MS/MS'),('1','6',422,'Opposite-polarity'),
    ('1','7',422,'undefined'),('1','999',404,'Unknown feature')])
def test_unsupported_pairs(workspace,a,b,code,message):
    r=request(a,b); assert r.status_code==code, r.text; assert message in r.json()['detail']


def test_stale_graph_revision_and_cutoff_invariance(workspace):
    paths,_,_=workspace
    base=client.get(NETWORK,params={'profile':FIXED}).json()
    filtered=client.get(NETWORK,params={'profile':FIXED,'min_similarity':.99}).json()
    revision=base['metadata']['comparison_revision']
    assert revision==filtered['metadata']['comparison_revision']
    assert request(revision=revision).status_code==200
    graph=json.loads(paths[FIXED].read_text()); graph['metadata']['disclaimer']+=' changed'; paths[FIXED].write_text(json.dumps(graph))
    assert request(revision=revision).status_code==409


def test_cache_shared_across_profiles_and_invalidated(workspace):
    _,_,mgf=workspace
    assert request().status_code==200
    assert request(profile=CENTERED).status_code==200
    assert _cached_dataset.cache_info().misses==1
    mgf.write_text(mgf.read_text()+'\n')
    r=request();assert r.status_code==503 and 'provenance' in r.json()['detail']


def test_missing_source_and_unsafe_path(workspace):
    paths,_,mgf=workspace
    mgf.unlink();assert request().status_code==503
    graph=json.loads(paths[FIXED].read_text());graph['metadata']['provenance']['mgf']['filename']='../outside.mgf';paths[FIXED].write_text(json.dumps(graph))
    assert request().status_code==503


def test_saved_edge_disagreement_is_not_silently_accepted(workspace):
    paths,_,_=workspace
    graph=json.loads(paths[FIXED].read_text());edge=graph['edges'][0];edge['score']=edge['cosine']=.8;paths[FIXED].write_text(json.dumps(graph))
    assert request(edge['source'],edge['target']).status_code==503


def test_real_arbitrary_pairs(monkeypatch):
    root=os.environ.get('WOOSTER_TEST_DATA')
    if not root:pytest.skip('set WOOSTER_TEST_DATA to verify real pair comparison')
    monkeypatch.setattr(main,'DATA_ROOT',Path(root));monkeypatch.delenv('WOOSTER_NETWORK_FILE',raising=False)
    _cached_dataset.cache_clear()
    for profile in (CENTERED,FIXED):
        graph=client.get(NETWORK,params={'profile':profile}).json()
        edges={tuple(sorted((e['source'],e['target']))):e for e in graph['edges']}
        edge=next(iter(edges.values()))
        r=request(edge['source'],edge['target'],profile);assert r.status_code==200,r.text
        assert r.json()['results']['modified_cosine']['matches']==edge['matches']
        # Use an actual spectral isolate with a nonempty processed spectrum.
        dataset=_cached_dataset.cache_info()
        assert dataset.currsize==1
        from app.spectral import preprocess,parse_preprocessing
        from app.spectral_comparison import source_dataset
        raw=source_dataset(main.selected_graph(profile),Path(root));config=parse_preprocessing(graph['metadata']['scoring_parameters'])
        isolate=next(n['id'] for n in graph['nodes'] if n['network_status']=='spectral_isolate' and preprocess(raw.spectra[n['id']],config).peak_count)
        r=request(isolate,edge['source'],profile,include_raw=True);assert r.status_code==200,r.text
        data=r.json();assert data['network']['status']!='retained';assert len(data['a']['raw']['mz'])==data['a']['raw_peak_count']
        assert tuple(sorted((isolate,edge['source']))) not in edges
    _cached_dataset.cache_clear()
