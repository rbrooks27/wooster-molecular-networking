"""Offline scoring: candidate relationships before graph filtering."""
import argparse
from dataclasses import asdict
from itertools import combinations
import hashlib
import json
from pathlib import Path
from time import perf_counter
from app.importers.msdial import load_dataset
from app.spectral import (ALGORITHM_VERSION, CENTERED_PROFILE, PREPROCESSING_PROFILES,
                          PreprocessingConfig, ScoringConfig, compare, preprocess,
                          preprocessing_config, preprocessing_profile)


def score_dataset(dataset, preprocessing=PreprocessingConfig(), scoring=ScoringConfig(), min_score=0.7, min_matched_peaks=6):
    if not 0 <= min_score <= 1 or type(min_matched_peaks) is not int or min_matched_peaks < 1:
        raise ValueError('invalid candidate thresholds')
    start = perf_counter()
    spectra = [preprocess(s, preprocessing) for _,s in sorted(dataset.spectra.items())]
    preprocessing_seconds = perf_counter()-start
    edges = []
    compared = skipped = 0
    usable = [s for s in spectra if s.peak_count >= min_matched_peaks]
    start = perf_counter()
    for a,b in combinations(usable,2):
        if (a.charge > 0) != (b.charge > 0):
            skipped += 1
            continue
        result = compare(a,b,scoring)
        compared += 1
        if result.score > min_score and result.matched_peaks >= min_matched_peaks:
            edges.append({'source':result.source,'target':result.target,'cosine':result.score,
                          'matched_peaks':result.matched_peaks,'effective_method':result.effective_method,
                          'matches':[asdict(m) for m in result.matches]})
    return {'algorithm':ALGORITHM_VERSION,'provenance':dataset.provenance,
            'parameters':{'preprocessing_profile':preprocessing_profile(preprocessing),
                          'preprocessing':asdict(preprocessing),'scoring':asdict(scoring),
                          'score_strictly_greater_than':min_score,'minimum_matches_inclusive':min_matched_peaks},
            'statistics':{'features':len(dataset.features),'input_spectra':len(spectra),
                          'raw_peaks':sum(s.raw_peak_count for s in spectra),
                          'retained_peaks':sum(s.peak_count for s in spectra),
                          'empty_after_preprocessing':sum(s.peak_count==0 for s in spectra),
                          'spectra_below_minimum_peaks':len(spectra)-len(usable),
                          'possible_pairs':len(spectra)*(len(spectra)-1)//2,'compared_pairs':compared,
                          'opposite_polarity_pairs_skipped':skipped,'candidate_edges':len(edges)},
            'timing_seconds':{'preprocessing':preprocessing_seconds,'comparison':perf_counter()-start},'edges':edges}


def benchmark_candidates(result, benchmark):
    """Candidate coverage, not final-network precision or chemical accuracy."""
    local = {tuple(sorted((e['source'],e['target']))):e['cosine'] for e in result['edges']}
    ref = {tuple(sorted((e['source'],e['target']))):e['cosine'] for e in benchmark['edges'] if e['source']!=e['target']}
    shared = sorted(local.keys() & ref.keys())
    return {'reference_edges':len(ref),'candidate_edges':len(local),'shared_edges':len(shared),
            'reference_edge_coverage':len(shared)/len(ref) if ref else None,
            'shared_edge_score_mae':sum(abs(local[k]-ref[k]) for k in shared)/len(shared) if shared else None,
            'note':'Candidate-stage comparison only; mutual top-K and component filtering not applied.'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ('table','mgf','output'):
        parser.add_argument('--'+arg, required=True,type=Path)
    parser.add_argument('--benchmark',type=Path)
    parser.add_argument('--profile', choices=PREPROCESSING_PROFILES, default=CENTERED_PROFILE,
                        help='Versioned preprocessing preset; original centered profile remains default')
    parser.add_argument('--method',choices=['cosine','modified_cosine'],default='modified_cosine')
    parser.add_argument('--intensity-power',type=float,choices=[0.5,1.0],default=0.5)
    parser.add_argument('--fragment-tolerance',type=float,default=0.05)
    parser.add_argument('--min-score',type=float,default=0.7)
    parser.add_argument('--min-matched-peaks',type=int,default=6)
    args = parser.parse_args()
    try:
        if args.output.resolve() in {p.resolve() for p in (args.table,args.mgf,args.benchmark) if p is not None}:
            raise ValueError('output must not overwrite inputs')
        dataset = load_dataset(args.table,args.mgf)
        reference = None
        if args.benchmark:
            reference = json.loads(args.benchmark.read_text())
            digest = hashlib.sha256(args.table.read_bytes().replace(b'\r\n',b'\n')).hexdigest()
            if digest != reference['inputs']['feature_table_sha256_lf_normalized'] or {n['id'] for n in reference['nodes']} != dataset.features.keys():
                raise ValueError('benchmark feature table does not match dataset')
        result = score_dataset(dataset,preprocessing_config(args.profile,intensity_power=args.intensity_power),
                               ScoringConfig(args.fragment_tolerance,args.method),args.min_score,args.min_matched_peaks)
        if reference:
            result['benchmark_candidate_comparison'] = benchmark_candidates(result,reference)
        args.output.parent.mkdir(parents=True,exist_ok=True)
        tmp = args.output.with_name(args.output.name+'.tmp')
        tmp.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
        tmp.replace(args.output)
        print(json.dumps({k:v for k,v in result.items() if k!='edges'},indent=2))
    except (OSError,ValueError,KeyError) as exc:
        parser.exit(2,f'Scoring failed: {exc}\n')


if __name__ == '__main__':
    main()
