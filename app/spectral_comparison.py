"""Read-only, provenance-bound on-demand comparison of two experimental spectra."""
from dataclasses import asdict
from functools import lru_cache
from hashlib import sha256
import json
import math
from pathlib import Path
from threading import RLock

from .importers.msdial import load_dataset
from .spectral import (ALGORITHM_VERSION, ScoringConfig, compare, parse_preprocessing,
                       preprocessing_profile, preprocess)

COMPARISON_VERSION = 'wooster-pair-comparison-v1'
_lock = RLock()


class ComparisonUnavailable(ValueError):
    """Saved graph and source spectra cannot be used together."""


class UnknownFeature(ValueError):
    pass


class UnsupportedPair(ValueError):
    pass


def graph_revision(graph):
    """Fingerprint the unfiltered graph, independent of browser display cutoff."""
    return sha256(json.dumps(graph, sort_keys=True, separators=(',', ':'),
                             allow_nan=False).encode()).hexdigest()


def _signature(path):
    stat = path.stat()
    return (stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns)


def _source_path(root, record):
    name = record['filename']
    digest = record['sha256']
    if (not isinstance(name, str) or not name or Path(name).name != name or
            name in ('.', '..') or '\\' in name or not isinstance(digest, str) or
            len(digest) != 64 or any(c not in '0123456789abcdef' for c in digest)):
        raise ComparisonUnavailable('Invalid source-file provenance')
    root = Path(root).resolve()
    path = (root / name).resolve()
    if path.parent != root:
        raise ComparisonUnavailable('Source file must be inside the local data directory')
    return path


@lru_cache(maxsize=1)
def _cached_dataset(table, mgf, table_sig, mgf_sig, table_hash, mgf_hash):
    dataset = load_dataset(table, mgf)
    if (_signature(table) != table_sig or _signature(mgf) != mgf_sig or
            dataset.provenance['table']['sha256'] != table_hash or
            dataset.provenance['mgf']['sha256'] != mgf_hash):
        raise ComparisonUnavailable('Source files differ from the saved network provenance')
    return dataset


def source_dataset(graph, data_root):
    """Cache one verified dataset. Changes to local file identity invalidate it."""
    try:
        provenance = graph['metadata']['provenance']
        table = _source_path(data_root, provenance['table'])
        mgf = _source_path(data_root, provenance['mgf'])
        with _lock:  # Avoid duplicate cold imports under concurrent requests.
            dataset = _cached_dataset(table, mgf, _signature(table), _signature(mgf),
                                      provenance['table']['sha256'], provenance['mgf']['sha256'])
        if dataset.provenance != provenance:
            raise ComparisonUnavailable('Source provenance differs from saved network')
        nodes = {n['id']: n for n in graph['nodes']}
        if nodes.keys() != dataset.features.keys() or any(
                n['has_msms'] != (fid in dataset.spectra) or
                n['mz'] != dataset.features[fid].mz or n['rt_min'] != dataset.features[fid].rt_min or
                n['adduct'] != dataset.features[fid].adduct or
                n['charge'] != (dataset.spectra[fid].charge if fid in dataset.spectra else None) or
                n['raw_peak_count'] != (dataset.spectra[fid].peak_count if fid in dataset.spectra else 0)
                for fid, n in nodes.items()):
            raise ComparisonUnavailable('Source features differ from saved network')
        return dataset
    except ComparisonUnavailable:
        raise
    except (OSError, ValueError, KeyError, TypeError, OverflowError) as exc:
        raise ComparisonUnavailable('Source spectra unavailable or invalid. Restore the original table and MGF in data/.') from exc


def _spectrum_record(dataset, spectrum, processed, include_raw):
    retained_max = max((spectrum.intensity[i] for i in processed.raw_indices), default=0.)
    record = {'id': spectrum.feature_id, 'precursor_mz': spectrum.precursor_mz,
              'rt_min': spectrum.rt_min, 'charge': spectrum.charge, 'adduct': spectrum.adduct,
              'annotation': dataset.features[spectrum.feature_id].annotation,
              'raw_peak_count': spectrum.peak_count, 'processed_peak_count': processed.peak_count,
              'processed': [{'raw_index': i, 'mz': mz, 'intensity': spectrum.intensity[i],
                             'relative_intensity': 100 * (spectrum.intensity[i]/retained_max),
                             'weight': weight}
                            for i, mz, weight in zip(processed.raw_indices, processed.mz, processed.weights)]}
    if include_raw:
        record['raw'] = {'mz': list(spectrum.fragment_mz), 'intensity': list(spectrum.intensity),
                         'base_peak_intensity': max(spectrum.intensity, default=0.)}
    return record


def compare_pair(graph, dataset, a_id, b_id, *, include_raw=False):
    """Score without network thresholds; annotate membership without changing it."""
    if a_id == b_id:
        raise UnsupportedPair('Select two distinct features.')
    for fid in (a_id, b_id):
        if fid not in dataset.features:
            raise UnknownFeature(f'Unknown feature: {fid}')
        if fid not in dataset.spectra:
            raise UnsupportedPair(f'Feature {fid} has no MS/MS spectrum.')
    a, b = dataset.spectra[a_id], dataset.spectra[b_id]
    if (a.charge > 0) != (b.charge > 0):
        raise UnsupportedPair('Opposite-polarity comparisons are unsupported.')
    try:
        meta = graph['metadata']
        if meta['algorithm'] != ALGORITHM_VERSION:
            raise ComparisonUnavailable('Unsupported saved scoring algorithm')
        params = meta['scoring_parameters']
        config = parse_preprocessing(params)
        scoring = ScoringConfig(**params['scoring'])
        floor, minimum = params['score_strictly_greater_than'], params['minimum_matches_inclusive']
        if (not math.isfinite(floor) or not 0 <= floor <= 1 or
                floor != meta['candidate_score_floor_exclusive'] or type(minimum) is not int or minimum < 1 or
                meta.get('preprocessing_profile', preprocessing_profile(config)) != preprocessing_profile(config)):
            raise ComparisonUnavailable('Invalid saved scoring thresholds or profile')
        pa, pb = preprocess(a, config), preprocess(b, config)
        if not pa.peak_count or not pb.peak_count:
            raise UnsupportedPair('At least one spectrum has no peaks after preprocessing; a cosine score is undefined.')
        results = {}
        for method in ('cosine', 'modified_cosine'):
            result = compare(pa, pb, ScoringConfig(scoring.fragment_tolerance_da, method))
            results[method] = {**asdict(result), 'matches': [asdict(m) for m in result.matches],
                               'matched_peaks': result.matched_peaks}
        chosen = results[scoring.method]
        key = {a_id, b_id}
        saved = next((e for e in graph['edges'] if {e['source'], e['target']} == key), None)
        passes_score = chosen['score'] > floor
        passes_matches = chosen['matched_peaks'] >= minimum
        if saved and (not passes_score or not passes_matches or
                      abs(saved['score'] - chosen['score']) > 1e-10 or
                      saved['matched_peaks'] != chosen['matched_peaks'] or
                      saved['effective_method'] != chosen['effective_method'] or
                      saved['matches'] != chosen['matches']):
            raise ComparisonUnavailable('Recalculated evidence disagrees with the saved edge. Rebuild the graph before comparing.')
        status = ('retained' if saved else 'eligible_not_retained' if passes_score and passes_matches else
                  'below_both' if not passes_score and not passes_matches else
                  'below_score' if not passes_score else 'below_matched_peaks')
        return {'comparison_version': COMPARISON_VERSION, 'algorithm': ALGORITHM_VERSION,
                'preprocessing_profile': preprocessing_profile(config), 'scoring_parameters': params,
                'provenance': dataset.provenance,
                'a': _spectrum_record(dataset, a, pa, include_raw),
                'b': _spectrum_record(dataset, b, pb, include_raw),
                'precursor_delta_b_minus_a_mz': b.precursor_mz - a.precursor_mz,
                'results': results,
                'network': {'status': status, 'method': scoring.method, 'passes_score': passes_score,
                            'passes_matches': passes_matches, 'saved_edge_score': saved['score'] if saved else None},
                'disclaimer': 'Spectral similarity is not a confirmed identification or proof of a chemical transformation. Match indices and shift direction use canonical source/target IDs.'}
    except (ComparisonUnavailable, UnsupportedPair):
        raise
    except (ValueError, KeyError, TypeError, OverflowError) as exc:
        raise ComparisonUnavailable('Saved comparison parameters or spectral evidence are invalid') from exc
