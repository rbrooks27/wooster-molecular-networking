"""Offline preprocessing hypothesis tests; never creates production graph artifacts."""
from __future__ import annotations

import argparse
from dataclasses import asdict, replace
import hashlib
from heapq import nlargest
from itertools import combinations, groupby
import json
import math
from pathlib import Path
from collections import Counter

import networkx as nx

from app.experimental_network import mutual_top_k, cap_components, pair_key
from app.importers.msdial import load_dataset
from app.spectral import ALGORITHM_VERSION, PreprocessingConfig, ProcessedSpectrum, compare, preprocess
from app.spectral_validation import classify, reference_edges

VERSION = 'wooster-window-hypothesis-v1'


def fixed_bin_indices(spectrum, *, exclusion=20., window_first=True, width=50., top_k=6):
    """Select top-k positive-intensity peaks in absolute, half-open m/z bins.

    This is an independent hypothesis, not copied or verified upstream code.
    The imported spectrum must be validated and sorted by its importer.
    Equal intensities favor earlier raw peak indices.
    """
    if not math.isfinite(width) or width <= 0 or not math.isfinite(exclusion) or exclusion < 0 or type(top_k) is not int or top_k < 1:
        raise ValueError('invalid preprocessing probe parameters')
    mz, intensity = spectrum.fragment_mz, spectrum.intensity
    eligible = (i for i, v in enumerate(intensity) if v > 0 and (window_first or abs(mz[i]-spectrum.precursor_mz)>exclusion))
    selected = []
    for _, group in groupby(eligible, key=lambda i: math.floor(mz[i]/width)):
        for i in nlargest(top_k, group, key=lambda i: (intensity[i], -i)):
            if not window_first or abs(mz[i]-spectrum.precursor_mz)>exclusion:
                selected.append(i)
    return tuple(sorted(selected))


def fixed_bin_spectrum(spectrum, *, exclusion=20., window_first=True):
    indices = fixed_bin_indices(spectrum, exclusion=exclusion, window_first=window_first)
    maximum = max((spectrum.intensity[i] for i in indices), default=1.)
    weights = [(spectrum.intensity[i]/maximum)**.5 for i in indices]
    norm = math.sqrt(math.fsum(w*w for w in weights))
    # The scorer needs a common normalization config. This object is internal
    # only: our report separately records the actual fixed-bin semantics.
    config = replace(PreprocessingConfig(), precursor_exclusion_da=exclusion)
    return ProcessedSpectrum(spectrum.feature_id, spectrum.precursor_mz, spectrum.charge,
                             tuple(spectrum.fragment_mz[i] for i in indices),
                             tuple(w/norm for w in weights) if norm else (),
                             indices, spectrum.peak_count, config)


def agreement(edges, reference):
    shared = edges.keys() & reference.keys()
    union = edges.keys() | reference.keys()
    return {'edges':len(edges), 'reference_edges':len(reference), 'shared_edges':len(shared),
            'local_only_edges':len(edges)-len(shared), 'reference_only_edges':len(reference)-len(shared),
            'precision_relative_to_reference':len(shared)/len(edges) if edges else None,
            'reference_coverage':len(shared)/len(reference) if reference else None,
            'jaccard':len(shared)/len(union) if union else None,
            'shared_score_mae':math.fsum(abs(edges[k]-reference[k]) for k in shared)/len(shared) if shared else None}


def evaluate_profile(dataset, reference, spectra):
    graph = nx.Graph()
    graph.add_nodes_from(sorted(dataset.features))
    scores, ref_scores, counts = {}, {}, Counter()
    compared = 0
    for a,b in combinations(sorted(spectra),2):
        if (spectra[a].charge>0)!=(spectra[b].charge>0):
            continue
        result = compare(spectra[a],spectra[b])
        compared += 1
        pair = (a,b)
        if pair in reference:
            ref_scores[pair] = result.score
            counts[classify(result.score,result.matched_peaks,6)] += 1
        if result.score>.7 and result.matched_peaks>=6:
            scores[pair] = result.score
            graph.add_edge(a,b,score=result.score)
    mutual_top_k(graph,10)
    cap_components(graph,100)
    edges = {pair_key(a,b):e['score'] for a,b,e in graph.edges(data=True)}
    components = list(nx.connected_components(graph))
    return {'retained_peaks':sum(s.peak_count for s in spectra.values()), 'compared_pairs':compared,
            'reference_classifications':dict(counts), 'unscored_reference_edges':len(reference)-len(ref_scores),
            'all_scored_reference_mae':math.fsum(abs(v-reference[k]) for k,v in ref_scores.items())/len(ref_scores) if ref_scores else None,
            'candidate_agreement':agreement(scores,reference), 'final_graph_agreement':agreement(edges,reference),
            'final_graph_statistics':{'features':graph.number_of_nodes(),'connected_nodes':sum(v>0 for _,v in graph.degree),
                                      'components':len(components),'nontrivial_components':sum(len(c)>1 for c in components),
                                      'largest_component':max(map(len,components),default=0),'maximum_degree':max((v for _,v in graph.degree),default=0)},
            'final_edge_differences':{'local_only':[list(k) for k in sorted(edges.keys()-reference.keys())],
                                      'reference_only':[list(k) for k in sorted(reference.keys()-edges.keys())]}}


def evaluate(dataset, benchmark):
    reference, loops = reference_edges(dataset,benchmark)
    scenarios = []
    profiles = [('baseline', 'centered', 50.,17.,False), ('centered_half_width_25','centered',25.,17.,False),
                ('fixed_bins_17_precursor_first','fixed_bins',50.,17.,False),
                ('fixed_bins_17_window_first','fixed_bins',50.,17.,True),
                ('fixed_bins_20_window_first','fixed_bins',50.,20.,True)]
    for name,method,width,exclusion,first in profiles:
        if method=='centered':
            config=replace(PreprocessingConfig(),window_half_width_da=width,precursor_exclusion_da=exclusion)
            spectra={fid:preprocess(s,config) for fid,s in dataset.spectra.items()}
        else:
            spectra={fid:fixed_bin_spectrum(s,exclusion=exclusion,window_first=first) for fid,s in dataset.spectra.items()}
        scenarios.append({'name':name,'preprocessing':{'window_kind':method,'width_da':width,
                          'width_meaning':'half_width' if method=='centered' else 'absolute_bin_width',
                          'top_peaks':6,'precursor_exclusion_da':exclusion,'window_first':first,'intensity_power':.5},
                          **evaluate_profile(dataset,reference,spectra)})
    return {'report_version':VERSION,'score_engine':ALGORITHM_VERSION,'source_provenance':dataset.provenance,
            'reference_task_id':benchmark.get('task_id'),'reference_workflow_version':benchmark.get('workflow_version'),
            'excluded_reference_self_loops':loops,'parameters':{'score_strictly_greater_than':.7,'minimum_matches_inclusive':6,
            'fragment_tolerance_da':.05,'method':'modified_cosine','mutual_top_k':10,'max_component_size':100},
            'limitations':['Source-informed hypotheses; the exact deployed upstream code has not been pinned.',
            'Agreement with this reference dataset does not establish chemical accuracy or general GNPS equivalence.',
            'The same benchmark was used for investigation and evaluation; independent validation is required.',
            'No production graph artifact or scoring defaults are modified.'], 'scenarios':scenarios}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('table','mgf','benchmark','output'):
        parser.add_argument('--'+name,type=Path,required=True)
    args=parser.parse_args()
    try:
        # Only this audit report filename is accepted, never a production graph.
        if args.output.name!='window_validation.json' or args.output.resolve() in {p.resolve() for p in (args.table,args.mgf,args.benchmark)}:
            raise ValueError('output must be a separate window_validation.json report')
        ref_bytes=args.benchmark.read_bytes()
        benchmark=json.loads(ref_bytes)
        normalized=hashlib.sha256(args.table.read_bytes().replace(b'\r\n',b'\n')).hexdigest()
        if normalized!=benchmark['inputs']['feature_table_sha256_lf_normalized']:
            raise ValueError('benchmark feature table hash mismatch')
        dataset=load_dataset(args.table,args.mgf)
        report=evaluate(dataset,benchmark)
        report['reference_sha256']=hashlib.sha256(ref_bytes).hexdigest()
        args.output.parent.mkdir(parents=True,exist_ok=True)
        tmp=args.output.with_name(args.output.name+'.tmp')
        tmp.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
        tmp.replace(args.output)
        print(json.dumps(report,indent=2,allow_nan=False))
    except (OSError,ValueError,KeyError,TypeError) as exc:
        parser.exit(2,f'Window validation failed: {exc}\n')


if __name__=='__main__':
    main()
