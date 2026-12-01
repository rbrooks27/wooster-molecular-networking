"""Strict adapter for MS-DIAL 5 GNPS-ready TSV + MGF exports.

Not a generic MSP/MGF parser or raw-instrument processing tool. Source IDs are
joined exactly; metadata tolerances check export rounding, not chemical identity.
"""
from __future__ import annotations

import argparse
from array import array
import hashlib
import json
import math
from pathlib import Path
import re
import sys
from time import perf_counter

from app.models import Dataset, Feature, Sample, Spectrum

JOIN_MZ_TOLERANCE_DA = 0.001
JOIN_RT_TOLERANCE_MIN = 0.001
REQUIRED = {
    'Alignment ID', 'Average Rt(min)', 'Average Mz', 'Metabolite name',
    'Adduct ion name', 'MS/MS included', 'MS/MS spectrum',
}


class ImportValidationError(ValueError):
    """An invalid or inconsistent analytical export."""


def fail(path: Path, line: int, message: str) -> None:
    raise ImportValidationError(f'{path.name}:{line}: {message}')


def nullable(value: str) -> str | None:
    return None if value.strip().lower() in {'', 'null', 'na', 'n/a'} else value.strip()


def number(value: str, path: Path, line: int, field: str, *, positive=False) -> float:
    try:
        n = float(value)
    except ValueError:
        fail(path, line, f'invalid number for {field}: {value[:80]!r}')
    if not math.isfinite(n) or n < 0 or (positive and n == 0):
        fail(path, line, f'out-of-range {field}: {value[:80]!r}')
    return n


def polarity(adduct: str, path: Path, line: int) -> str:
    if adduct.endswith(('+', '-')):
        return adduct[-1]
    fail(path, line, f'unsupported adduct polarity: {adduct!r}')


def read_features(path: Path) -> tuple[dict[str, Feature], tuple[Sample, ...]]:
    features: dict[str, Feature] = {}
    with path.open(encoding='utf-8-sig', newline='') as handle:
        # This verified export dialect uses literal tab-delimited fields with
        # large embedded spectra. Avoid CSV's global field size limit and do
        # not copy the redundant MS/MS text into each Feature record.
        rows = enumerate(handle, 1)
        preamble: dict[str, list[str]] = {}
        for line_no, raw in rows:
            cols = raw.rstrip('\r\n').split('\t')
            if 'Alignment ID' in cols:
                header = cols
                break
            for name in ('Class', 'File type', 'Injection order'):
                if name in cols:
                    preamble[name] = cols
        else:
            fail(path, 0, 'missing Alignment ID header')
        if len(header) != len(set(header)) or not REQUIRED <= set(header):
            fail(path, line_no, 'duplicate or missing required columns')
        start = header.index('MS/MS spectrum') + 1
        if not REQUIRED <= set(header[:start]):
            fail(path, line_no, 'invalid metadata column order')
        if start == len(header) or any(not name.strip() for name in header[start:]):
            fail(path, line_no, 'missing or empty sample names')
        if set(preamble) != {'Class', 'File type', 'Injection order'} or any(
            len(row) != len(header) or row[start - 1] != key for key, row in preamble.items()
        ):
            fail(path, line_no, 'invalid sample metadata preamble')
        samples = []
        for i in range(start, len(header)):
            order = number(preamble['Injection order'][i], path, line_no, 'Injection order', positive=True)
            if not order.is_integer():
                fail(path, line_no, 'non-integer injection order')
            samples.append(Sample(header[i], preamble['File type'][i], preamble['Class'][i], int(order)))
        for line_no, raw in rows:
            if not raw.strip():
                continue
            cols = raw.rstrip('\r\n').split('\t')
            if len(cols) != len(header):
                fail(path, line_no, f'expected {len(header)} columns, got {len(cols)}')
            row = dict(zip(header, cols))
            fid = row['Alignment ID'].strip()
            if not re.fullmatch(r'0|[1-9][0-9]*', fid) or fid in features:
                fail(path, line_no, f'invalid or duplicate Alignment ID: {fid!r}')
            flag = row['MS/MS included'].strip().lower()
            if flag not in {'true', 'false'}:
                fail(path, line_no, f'invalid MS/MS included: {flag!r}')
            name = nullable(row['Metabolite name'])
            adduct = row['Adduct ion name'].strip()
            metadata = {k: nullable(row[k]) for k in header[:start] if k not in {'MS/MS spectrum', 'MS1 isotopic spectrum'}}
            features[fid] = Feature(
                fid, number(row['Average Mz'], path, line_no, 'Average Mz', positive=True),
                number(row['Average Rt(min)'], path, line_no, 'Average Rt(min)'),
                polarity(adduct, path, line_no), adduct,
                None if name is None or name.lower() == 'unknown' else name,
                flag == 'true',
                {s.name: None if nullable(row[s.name]) is None else number(row[s.name], path, line_no, s.name) for s in samples},
                metadata,
            )
    if not features:
        fail(path, 0, 'no feature records')
    return features, tuple(samples)


def read_spectra(path: Path) -> dict[str, Spectrum]:
    spectra: dict[str, Spectrum] = {}
    headers: dict[str, str] | None = None
    mz = array('d')
    intensity = array('d')
    with path.open(encoding='utf-8-sig') as handle:
        for line_no, raw in enumerate(handle, 1):
            line = raw.strip()
            if not line:
                continue
            if line == 'BEGIN IONS':
                if headers is not None:
                    fail(path, line_no, 'nested spectrum block')
                headers = {}
                mz, intensity = array('d'), array('d')
            elif headers is None:
                fail(path, line_no, 'content outside spectrum block')
            elif line == 'END IONS':
                required = {'SCANS', 'PEPMASS', 'RTINMINUTES', 'CHARGE', 'ION', 'MSLEVEL'}
                if not required <= headers.keys() or headers['MSLEVEL'] != '2':
                    fail(path, line_no, 'missing required MGF metadata or non-MS2 spectrum')
                fid = headers['SCANS']
                if not re.fullmatch(r'0|[1-9][0-9]*', fid) or fid in spectra:
                    fail(path, line_no, f'invalid or duplicate SCANS: {fid!r}')
                charge = re.fullmatch(r'([1-9][0-9]*)([+-])', headers['CHARGE'])
                adduct = headers['ION']
                if charge is None or charge[2] != polarity(adduct, path, line_no):
                    fail(path, line_no, 'invalid or inconsistent charge')
                if not mz or not any(intensity):
                    fail(path, line_no, f'empty or zero-intensity spectrum: {fid}')
                spectra[fid] = Spectrum(
                    fid, number(headers['PEPMASS'], path, line_no, 'PEPMASS', positive=True),
                    number(headers['RTINMINUTES'], path, line_no, 'RTINMINUTES'),
                    int(charge[1]) * (1 if charge[2] == '+' else -1), adduct, mz, intensity,
                )
                headers = None
            elif '=' in line:
                key, value = line.split('=', 1)
                if mz or key in headers:
                    fail(path, line_no, 'misplaced or duplicate MGF header')
                headers[key] = value.strip()
            else:
                parts = line.split()
                if len(parts) != 2:
                    fail(path, line_no, 'expected fragment m/z and intensity')
                x = number(parts[0], path, line_no, 'fragment m/z', positive=True)
                y = number(parts[1], path, line_no, 'fragment intensity')
                if mz and x < mz[-1]:
                    fail(path, line_no, 'fragment m/z values must be sorted')
                mz.append(x)
                intensity.append(y)
        if headers is not None:
            fail(path, line_no, 'unterminated spectrum block')
    return spectra


def digest(path: Path) -> str:
    with path.open('rb') as handle:
        return hashlib.file_digest(handle, 'sha256').hexdigest()


def load_dataset(table_path: str | Path, mgf_path: str | Path) -> Dataset:
    table, mgf = Path(table_path), Path(mgf_path)
    features, samples = read_features(table)
    spectra = read_spectra(mgf)
    orphaned = spectra.keys() - features.keys()
    if orphaned:
        raise ImportValidationError(f'orphaned spectra: {sorted(orphaned)[:10]}')
    expected = {fid for fid, feature in features.items() if feature.msms_included}
    if expected != spectra.keys():
        raise ImportValidationError(f'MS/MS flags disagree with MGF IDs: missing={sorted(expected - spectra.keys())[:10]}, unexpected={sorted(spectra.keys() - expected)[:10]}')
    for fid, spectrum in spectra.items():
        feature = features[fid]
        if abs(feature.mz - spectrum.precursor_mz) > JOIN_MZ_TOLERANCE_DA:
            raise ImportValidationError(f'feature {fid}: precursor m/z mismatch')
        if abs(feature.rt_min - spectrum.rt_min) > JOIN_RT_TOLERANCE_MIN:
            raise ImportValidationError(f'feature {fid}: retention-time mismatch')
        if feature.adduct != spectrum.adduct:
            raise ImportValidationError(f'feature {fid}: adduct mismatch')
    return Dataset(features, spectra, samples, {
        'format': 'msdial5-gnps-ready-v1',
        'table': {'filename': table.name, 'sha256': digest(table)},
        'mgf': {'filename': mgf.name, 'sha256': digest(mgf)},
        'join_key': 'Alignment ID = SCANS',
        'join_mz_tolerance_da': JOIN_MZ_TOLERANCE_DA,
        'join_rt_tolerance_min': JOIN_RT_TOLERANCE_MIN,
        'annotation_source': 'MS-DIAL export; candidate labels, not confirmed identifications',
    })


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--table', required=True, type=Path)
    parser.add_argument('--mgf', required=True, type=Path)
    args = parser.parse_args()
    start = perf_counter()
    try:
        dataset = load_dataset(args.table, args.mgf)
    except (ImportValidationError, OSError, UnicodeError) as exc:
        parser.exit(2, f'Import failed: {exc}\n')
    print(json.dumps(dataset.summary(), indent=2))
    print(f'Import elapsed: {perf_counter() - start:.2f} seconds', file=sys.stderr)


if __name__ == '__main__':
    main()
