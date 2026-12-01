"""Contract tests for the verified GNPS-ready export dialect."""
from pathlib import Path
import os

import pytest

from app.importers.msdial import ImportValidationError, load_dataset


HEADER = ['Alignment ID', 'Average Rt(min)', 'Average Mz', 'Metabolite name', 'Adduct ion name', 'MS/MS included', 'Formula', 'MS/MS spectrum', 'Blank', 'Mix']
ROW1 = ['28', '6.289', '74.05982', 'Candidate A', '[M+H]+', 'True', 'null', '50:20 60:30', '3', '45']
ROW2 = ['29', '7.0', '120.1', 'Unknown', '[M+H]+', 'False', 'null', '', '0', '99']
MGF = '''BEGIN IONS
SCANS=28
PEPMASS=74.05982
MSLEVEL=2
CHARGE=1+
RTINMINUTES=6.288767
ION=[M+H]+
50 20
60 30
END IONS
'''


def inputs(tmp_path, rows=None, mgf=MGF):
    table = tmp_path / 'features.txt'
    spectra = tmp_path / 'spectra.mgf'
    records = [[''] * 7 + ['Class', '0', '1'], [''] * 7 + ['File type', 'Blank', 'Sample'], [''] * 7 + ['Injection order', '1', '2'], HEADER, *(rows if rows is not None else [ROW1, ROW2])]
    table.write_text('\n'.join('\t'.join(r) for r in records) + '\n', encoding='utf-8')
    spectra.write_text(mgf, encoding='utf-8')
    return table, spectra


def test_import_preserves_features_spectra_samples(tmp_path):
    data = load_dataset(*inputs(tmp_path))
    assert set(data.features) == {'28', '29'}
    assert set(data.spectra) == {'28'}
    assert data.features['28'].annotation == 'Candidate A'
    assert data.features['29'].annotation is None
    assert data.features['28'].abundances == {'Blank': 3, 'Mix': 45}
    assert list(data.spectra['28'].fragment_mz) == [50, 60]
    assert list(data.spectra['28'].intensity) == [20, 30]
    assert data.summary()['features_without_msms'] == 1
    assert data.summary()['blank_columns'] == 1
    assert len(data.provenance['mgf']['sha256']) == 64


@pytest.mark.parametrize(('rows', 'mgf', 'message'), [
    ([ROW1, ROW1], MGF, 'duplicate Alignment ID'),
    (None, MGF + MGF, 'duplicate SCANS'),
    (None, MGF.replace('SCANS=28', 'SCANS=99'), 'orphaned spectra'),
    (None, '', 'MS/MS flags disagree'),
    (None, MGF.replace('PEPMASS=74.05982', 'PEPMASS=75'), 'precursor m/z mismatch'),
    (None, MGF.replace('RTINMINUTES=6.288767', 'RTINMINUTES=7'), 'retention-time mismatch'),
    (None, MGF.replace('ION=[M+H]+', 'ION=[M+Na]+'), 'adduct mismatch'),
    (None, MGF.replace('50 20', '50 -20'), 'out-of-range fragment intensity'),
    (None, MGF.replace('50 20', '50 nan'), 'out-of-range fragment intensity'),
    (None, MGF.replace('50 20', '70 20'), 'must be sorted'),
    (None, MGF.replace('END IONS', ''), 'unterminated spectrum'),
    (None, MGF.replace('50 20\n60 30\n', ''), 'empty or zero-intensity'),
    (None, MGF.replace('CHARGE=1+', 'CHARGE=1-'), 'inconsistent charge'),
    ([ROW1[:-1]], MGF, 'expected 10 columns'),
])
def test_rejects_invalid_input(tmp_path, rows, mgf, message):
    with pytest.raises(ImportValidationError, match=message):
        load_dataset(*inputs(tmp_path, rows, mgf))


def test_large_embedded_field(tmp_path):
    row = ROW1.copy()
    row[7] = '50:20 ' * 40000
    assert load_dataset(*inputs(tmp_path, [row, ROW2])).spectra['28'].peak_count == 2


@pytest.mark.skipif(not os.environ.get('WOOSTER_TEST_DATA'), reason='Local experimental dataset not bundled')
def test_real_calibration_export():
    root = Path(os.environ['WOOSTER_TEST_DATA'])
    data = load_dataset(root / 'GnpsTable_0_202611191518.txt', root / 'GnpsMgf_0_202611191518.mgf')
    stats = data.summary()
    assert stats['features'] == 3247
    assert stats['features_with_msms'] == 584
    assert stats['features_without_msms'] == 2663
    assert stats['fragment_peaks'] == 7702075
    assert stats['sample_columns'] == 8
    assert stats['blank_columns'] == 2
    assert stats['polarities'] == ['+']
