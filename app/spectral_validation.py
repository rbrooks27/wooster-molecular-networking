"""Offline reference-edge diagnostics; production scoring remains unchanged."""
import argparse
from collections import Counter
from dataclasses import asdict, replace
import hashlib
from itertools import combinations
import json
import math
from pathlib import Path
from app.importers.msdial import load_dataset, digest
from app.spectral import ALGORITHM_VERSION, PreprocessingConfig, ScoringConfig, preprocess, compare

LABELS = ('pass', 'matched_peaks_only', 'cosine_only', 'both', 'missing_msms', 'opposite_polarity')


def reference_edges(dataset, benchmark):
    nodes = benchmark['nodes']
    ids = {n['id'] for n in nodes}
    if len(ids) != len(nodes) or ids != dataset.features.keys():
        raise ValueError('benchmark feature identifiers do not match dataset')
    for n in nodes:
        if 'has_input_msms' in n and (type(n['has_input_msms']) is not bool or n['has_input_msms'] != (n['id'] in dataset.spectra)):
            raise ValueError('benchmark MS/MS coverage disagrees with dataset')
    ref, loops = {}, 0
    for e in benchmark['edges']:
        a,b = e['source'],e['target']
        if a not in ids or b not in ids:
            raise ValueError('invalid benchmark endpoints')
        if a == b:
            loops += 1
            continue
        key = tuple(sorted((a,b)))
        score = e['cosine']
        if key in ref or isinstance(score,bool) or not isinstance(score,(int,float)) or not math.isfinite(score) or not 0 <= score <= 1:
            raise ValueError('duplicate or invalid benchmark edge')
        ref[key] = score
    if not ref:
        raise ValueError('benchmark contains no distinct-feature edges')
    return dict(sorted(ref.items())),loops


def classify(score, matches, min_matches):
    score_ok, peaks_ok = score > .7, matches >= min_matches
    if score_ok and peaks_ok: return 'pass'
    if score_ok: return 'matched_peaks_only'
    if peaks_ok: return 'cosine_only'
    return 'both'


def configurations():
    """One-factor perturbations, not proposed new defaults."""
    p,s = PreprocessingConfig(),ScoringConfig()
    return [
        ('baseline',p,s,6),
        ('min_matches_5',p,s,5),
        ('min_matches_7',p,s,7),
        ('direct_only',p,replace(s,method='cosine'),6),
        ('linear_intensity',replace(p,intensity_power=1.),s,6),
        ('window_top_8',replace(p,window_top_peaks=8),s,6),
        ('window_top_10',replace(p,window_top_peaks=10),s,6),
        ('window_half_width_25',replace(p,window_half_width_da=25.),s,6),
        ('fragment_tolerance_0.02',p,replace(s,fragment_tolerance_da=.02),6),
        ('fragment_tolerance_0.10',p,replace(s,fragment_tolerance_da=.10),6),
    ]


def evaluate(dataset, benchmark, *, all_pairs=False):
    ref, loops = reference_edges(dataset, benchmark)
    endpoint_ids = {fid for pair in ref for fid in pair}
    ids = sorted(dataset.spectra.keys() if all_pairs else dataset.spectra.keys() & endpoint_ids)
    prep_cache, result_cache, profiles = {},{},[]
    reports, baseline_pass = [],set()
    for name,p,s,min_matches in configurations():
        if p not in prep_cache:
            prep_cache[p]={fid:preprocess(dataset.spectra[fid],p) for fid in ids}
            # Include exact retained peak evidence for reference endpoints only.
            profiles.append({'id':len(profiles),'parameters':asdict(p),'spectra':[
                {'feature_id':fid,'precursor_mz':ps.precursor_mz,'charge':ps.charge,
                 'raw_peak_count':ps.raw_peak_count,
                 'retained_peaks':[{'raw_index':i,'mz':mz,'raw_intensity':dataset.spectra[fid].intensity[i],
                                    'normalized_weight':weight} for i,mz,weight in zip(ps.raw_indices,ps.mz,ps.weights)]}
                for fid,ps in prep_cache[p].items() if fid in endpoint_ids]})
        spectra=prep_cache[p]
        key=(p,s)
        if key not in result_cache:
            ref_results, passing_counts, comparisons = {},Counter(),0
            pairs=combinations(ids,2) if all_pairs else iter(ref)
            for a,b in pairs:
                if a not in spectra or b not in spectra or (spectra[a].charge>0)!=(spectra[b].charge>0):
                    continue
                r=compare(spectra[a],spectra[b],s)
                comparisons+=1
                if (a,b) in ref: ref_results[(a,b)]=r
                if all_pairs and r.score > .7: passing_counts[r.matched_peaks]+=1
            result_cache[key]=(ref_results,passing_counts,comparisons)
        ref_results,passing_counts,comparisons=result_cache[key]
        counts=Counter({k:0 for k in LABELS})
        passed, rows=set(),[]
        for (a,b),gnps_score in ref.items():
            r=ref_results.get((a,b))
            row={'source':a,'target':b,'gnps_cosine':gnps_score}
            if r is None:
                reason='missing_msms' if a not in spectra or b not in spectra else 'opposite_polarity'
                row.update(wooster_cosine=None,matched_peaks=None)
            else:
                reason=classify(r.score,r.matched_peaks,min_matches)
                row.update(wooster_cosine=r.score,matched_peaks=r.matched_peaks,
                           source_retained_peaks=spectra[a].peak_count,target_retained_peaks=spectra[b].peak_count,
                           direct_matches=sum(m.shift_da==0 for m in r.matches),shifted_matches=sum(m.shift_da!=0 for m in r.matches),
                           effective_method=r.effective_method)
                if name=='baseline': row['matches']=[asdict(m) for m in r.matches]
            row['classification']=reason
            counts[reason]+=1
            if reason=='pass': passed.add((a,b))
            rows.append(row)
        if name=='baseline': baseline_pass=passed
        errors=[abs(r.score-ref[k]) for k,r in ref_results.items()]
        pass_errors=[abs(ref_results[k].score-ref[k]) for k in passed]
        report={'name':name,'preprocessing':asdict(p),'scoring':asdict(s),'score_strictly_greater_than':.7,'minimum_matches_inclusive':min_matches,
                'preprocessing_profile_id':list(prep_cache).index(p),'preprocessed_spectra':len(spectra),'retained_peaks':sum(x.peak_count for x in spectra.values()),
                'compared_pairs':comparisons,'reference_edges':len(ref),'classification_counts':dict(counts),'reference_edges_passing':len(passed),
                'reference_edge_coverage':len(passed)/len(ref),'newly_passing_vs_baseline':len(passed-baseline_pass),'lost_vs_baseline':len(baseline_pass-passed),
                'all_scored_reference_mae':math.fsum(errors)/len(errors) if errors else None,
                'passing_reference_mae':math.fsum(pass_errors)/len(pass_errors) if pass_errors else None,
                'reference_pairs':rows}
        if all_pairs:
            candidates=sum(n for matches,n in passing_counts.items() if matches>=min_matches)
            report.update(candidate_edges=candidates,candidate_precision_relative_to_reference=len(passed)/candidates if candidates else None,
                          candidate_jaccard=len(passed)/(candidates+len(ref)-len(passed)))
        reports.append(report)
    return {'report_version':'wooster-spectral-validation-v1','algorithm':ALGORITHM_VERSION,'provenance':dataset.provenance,
            'reference_task_id':benchmark.get('task_id'),'reference_workflow_version':benchmark.get('workflow_version'),
            'reference_parameters':benchmark.get('parameters'),'excluded_reference_self_loops':loops,
            'scope':'all_pairs_candidate_stage' if all_pairs else 'reference_edges_only',
            'limitations':['GNPS reference agreement is not chemical accuracy or independent validation.',
                           'Candidate-stage metrics exclude mutual Top-K and component filtering.',
                           'Reference-only experiments cannot measure non-reference candidate edges or precision.',
                           'Reference edge export lacks GNPS matched-fragment identities and counts; causes of disagreement remain hypotheses.',
                           'Perturbations are exploratory, not calibrated defaults. The same reference dataset is used throughout.',
                           'The benchmark supplies a normalized table hash but not a reference MGF byte hash. Local input hashes are recorded.'],
            'preprocessing_profiles':profiles,'scenarios':reports}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for arg in ('table','mgf','benchmark','output'):
        parser.add_argument('--'+arg,type=Path,required=True)
    parser.add_argument('--all-pairs',action='store_true',help='Evaluate all available spectral pairs, not only reference edges')
    args=parser.parse_args()
    try:
        if args.output.resolve() in {p.resolve() for p in (args.table,args.mgf,args.benchmark)}:
            raise ValueError('output must not overwrite inputs')
        benchmark=json.loads(args.benchmark.read_text())
        normalized=hashlib.sha256(args.table.read_bytes().replace(b'\r\n',b'\n')).hexdigest()
        if normalized!=benchmark['inputs']['feature_table_sha256_lf_normalized']:
            raise ValueError('benchmark feature table hash mismatch')
        dataset=load_dataset(args.table,args.mgf)
        report=evaluate(dataset,benchmark,all_pairs=args.all_pairs)
        report['reference_sha256']=digest(args.benchmark)
        report['feature_table_sha256_lf_normalized']=normalized
        args.output.parent.mkdir(parents=True,exist_ok=True)
        tmp=args.output.with_name(args.output.name+'.tmp')
        tmp.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
        tmp.replace(args.output)
        print(json.dumps({'scope':report['scope'],'output':str(args.output),'scenarios':[{k:v for k,v in r.items() if k!='reference_pairs'} for r in report['scenarios']]},indent=2))
    except (OSError,ValueError,KeyError,TypeError) as exc:
        parser.exit(2,f'Validation failed: {exc}\n')


if __name__=='__main__':
    main()
