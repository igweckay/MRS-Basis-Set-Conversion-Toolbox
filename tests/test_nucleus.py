"""
tests/test_nucleus.py
A basis set of another nucleus than 1H (31P): written at its nucleus' ppm at 0 Hz (0 ppm for
31P, PCr there, as FSL-MRS, the NIfTI-MRS tools, FID-A's io_loadspec_twix, VeSPA and PyAMARES
read it) where the format can hold it, and refused where the tool fits 1H only.

Run from the repository root: python -m pytest tests
"""

import os
import shutil
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, 'basis_converter'))

from core.detect import detect_format                   # noqa: E402
from core.load import fill_missing, load_basis          # noqa: E402
from core.write import write_basis                      # noqa: E402
from writers.centre import (CENTRES, GAMMA, field_of,   # noqa: E402
                            nucleus_of, set_nucleus)

SW, N, B0 = 5000.0, 4096, 7.0
SF = B0 * GAMMA['31P']                                   # MHz
LINES = {'PCr': [0.0], 'Pi': [4.84], 'GPC': [2.94]}      # ppm, spant's 31P shifts


def _fid(ppms, centre=0.0, lw=3.0):
    """A basis FID of singlets at `ppms`: a line at ppm is at +SF * (ppm - centre) Hz."""
    t = np.arange(N) / SW
    return sum(np.exp(2j * np.pi * SF * (p - centre) * t) for p in ppms) * np.exp(-np.pi * lw * t)


def _set(nucleus='31P'):
    return [{'fid': _fid(ppms), 'sw': SW, 'sf': SF, 'n': N, 'name': name, 'te': 0.0,
             'nucleus': nucleus} for name, ppms in LINES.items()]


def _peak_ppm(fid, sw, sf, centre=0.0):
    """The ppm of the largest line of a basis FID read at `centre`."""
    spec = np.fft.fftshift(np.fft.fft(fid))
    hz = np.fft.fftshift(np.fft.fftfreq(len(fid), 1 / sw))
    return centre + hz[np.abs(spec).argmax()] / sf


def test_a_nucleus_is_named_one_way_and_a_set_holds_one():
    assert [nucleus_of({'nucleus': n}) for n in ('31P', '31p', 'P31', ' 31P ')] == ['31P'] * 4
    assert nucleus_of({}) == nucleus_of({'nucleus': None}) == '1H'
    assert CENTRES['31P'] == 0.0 and CENTRES['1H'] == 4.65
    assert abs(field_of({'sf': SF, 'nucleus': '31P'}) - B0) < 1e-12
    with pytest.raises(ValueError, match='19F'):
        nucleus_of({'nucleus': '19F'})
    with pytest.raises(ValueError, match='mixes'):
        set_nucleus([{'nucleus': '31P'}, {}])


@pytest.mark.parametrize('tool', ['fsLmrs', 'fida', 'niftimrs'])
def test_a_31p_set_reads_back_as_31p_with_its_lines_where_they_were(tool, tmp_path):
    """FSL-MRS (basis_nucleus, centralShift), FID-A (nucleus, gamma) and NIfTI-MRS
    (ResonantNucleus, SpecFreqChemShift) state the nucleus; the FID is at 0 ppm, PCr at 0 Hz."""
    if tool == 'niftimrs' and not shutil.which('spec2nii'):
        pytest.skip('spec2nii is not installed')
    basis = _set()
    written = write_basis(basis, tool, 'default', str(tmp_path))
    back = {b['name']: b for b in load_basis(written, detect_format(written)['format'])}

    for core in basis:
        got = back[core['name']]
        assert nucleus_of(got) == '31P', tool
        assert got['centerFreq'] in (None, 0.0), tool
        assert abs(got['sf'] - SF) < 1e-6, tool
        assert np.allclose(got['fid'], core['fid'], atol=1e-6 * np.abs(core['fid']).max()), tool
        assert abs(_peak_ppm(got['fid'], got['sw'], got['sf']) - LINES[core['name']][0]) < 0.01


def test_fida_states_the_31p_gamma_field_and_ppm_axis(tmp_path):
    """As FID-A's io_loadspec_twix has a 31P scan: gamma 17.235 MHz/T, ppm = -f / (Bo gamma)."""
    import scipy.io as sio
    path = write_basis(_set()[:1], 'fida', 'default', str(tmp_path))[0]
    out = sio.loadmat(path, squeeze_me=True)['out']

    assert str(out['nucleus'].item()) == '31P'
    assert float(out['gamma'].item()) == 17.235e6                 # Hz/T, as sim_readout writes 1H's
    assert abs(float(out['Bo'].item()) - B0) < 1e-12
    ppm = np.asarray(out['ppm'].item(), dtype=float).ravel()
    assert abs((ppm[0] + ppm[-1]) / 2) < 1e-9 and float(out['centerFreq'].item()) == 0.0


def test_a_31p_set_moved_to_another_centre_is_written_back_at_0_ppm(tmp_path):
    """A set stating another ppm at 0 Hz (centerFreq) is shifted to its nucleus' centre."""
    pcr = _set()[0]
    moved = dict(pcr, fid=_fid([0.0], centre=2.0), centerFreq=2.0)
    written = write_basis([moved], 'fsLmrs', 'default', str(tmp_path))
    back = load_basis(written, detect_format(written)['format'])[0]

    assert np.allclose(back['fid'], pcr['fid'], atol=1e-6 * np.abs(pcr['fid']).max())


def test_the_nucleus_a_format_cannot_state_can_be_given():
    """fill_missing gives a set read from a format with no nucleus field the one it is."""
    basis = [{'fid': _fid([0.0]), 'sw': SW, 'sf': SF, 'name': 'PCr'}]
    fill_missing(basis, {'nucleus': '31P'})
    assert set_nucleus(basis) == '31P' and field_of(basis[0]) == pytest.approx(B0)


def test_priors_of_a_31p_set_hold_absolute_31p_ppm(tmp_path):
    """VeSPA (<nucleus>31P, lines absolute: VeSPA reads another nucleus at 0 ppm), PyAMARES
    (carrier 0, PCr's), OXSA (chemShift from a carrier at 0 ppm) and GAVA / MIDAS: PCr at 0 ppm,
    Pi at 4.84; VeSPA counts each line as a spin (its literature table is 1H)."""
    import xml.etree.ElementTree as ET
    from readers.read_pyamares import read_pyamares
    basis = _set()

    vespa = write_basis(basis, 'vespa_analysis', 'default', str(tmp_path / 'vespa'))[0]
    prior = ET.parse(vespa).getroot().find('prior')
    assert prior.findtext('nucleus') == '31P'
    for met in prior.findall('prior_metabolite'):
        ppm = [float(line.findtext('ppm')) for line in met.findall('line')]
        assert abs(ppm[0] - LINES[met.findtext('name')][0]) < 0.01
        assert int(met.findtext('spins')) == len(ppm)
    back = {b['name']: b for b in load_basis([vespa], detect_format([vespa])['format'])}
    assert back['Pi']['nucleus'] == '31P'
    pi = back['Pi']                       # a prior states no frequency: read_vespa's 123.26 MHz
    assert abs(_peak_ppm(pi['fid'], pi['sw'], pi['sf'] or 123.26) - 4.84) < 0.01

    csv = write_basis(basis, 'pyamares', 'default', str(tmp_path / 'pyamares'))[0]
    read = read_pyamares(csv)
    shifts = dict(zip(read['names'], read['chemicalshift']))
    assert abs(shifts['PCr']) < 0.01 and abs(shifts['Pi'] - 4.84) < 0.01
    assert 'carrier=0 ' in open(csv).read()

    oxsa = open(write_basis(basis, 'oxsa', 'default', str(tmp_path / 'oxsa'))[0]).read()
    assert 'carrier (0 Hz) at 0 ppm' in oxsa and 'chemShift in ppm relative to the carrier, 0 ppm' in oxsa

    for tool in ('gava', 'midas'):
        text = open(write_basis(basis, tool, 'default', str(tmp_path / tool))[0]).read()
        half = round(SW / 2 / SF, 3)                     # the range about the set's 0 ppm
        assert f'PPM Start={-half} PPM End={half}' in text, tool


@pytest.mark.parametrize('tool, fmt', [
    ('osprey', 'mat'), ('osprey', 'basis'), ('osprey', 'nifti'), ('mrscloud', 'default'),
    ('marss', 'mat_individual'), ('marss', 'mat_combined'), ('marss', 'raw'),
    ('profit', 'default'), ('spinwizard', 'default'), ('inspector', 'default'),
    ('mrssim', 'default')])
def test_formats_for_1h_only_refuse_a_31p_set(tool, fmt, tmp_path):
    """Their tools fit 1H only, or their files cannot say where another nucleus' ppm are:
    written, the set would be read at 4.65 ppm."""
    with pytest.raises(ValueError, match='1H only; this basis set is 31P'):
        write_basis(_set(), tool, fmt, str(tmp_path))
    assert not os.listdir(tmp_path)


def test_a_set_stating_1h_says_so_and_one_stating_none_is_written_as_before(tmp_path):
    """FSL-MRS gets the nucleus and its centre where the set states one; a set stating none is
    written as it was (FSL-MRS then takes 1H and 4.65 ppm itself)."""
    import json
    stated = [dict(core, nucleus='1H') for core in _set()[:1]]
    none = [{k: v for k, v in core.items() if k != 'nucleus'} for core in _set()[:1]]

    one = json.load(open(write_basis(stated, 'fsLmrs', 'default', str(tmp_path / 'a'))[0]))['basis']
    two = json.load(open(write_basis(none, 'fsLmrs', 'default', str(tmp_path / 'b'))[0]))['basis']
    assert one['basis_nucleus'] == '1H' and one['centralShift'] == 4.65
    assert 'basis_nucleus' not in two and 'centralShift' not in two


@pytest.mark.parametrize('fmt', ['basis', 'raw'])
def test_lcmodel_files_of_a_31p_set_are_at_4_65_ppm_as_lcmodel_reads_them(fmt, tmp_path):
    """LCModel reads a basis with 4.65 ppm at 0 Hz whatever the nucleus (LCModel.f: jshift =
    ishift + nint((4.65 - ppmcen) / ppminc_basis)); MRSpecLAB's 31P .BASIS is written so, with
    ISHIFT 0 and HZPPPM the 31P frequency, and fitted with PPMCEN 0. Read back, PCr is at 0 ppm."""
    basis = _set()
    written = write_basis(basis, 'lcmodel', fmt, str(tmp_path))
    back = {b['name']: b for b in load_basis(written, detect_format(written)['format'],
                                             sw=SW, sf=SF)}

    for core in basis:
        got = back[core['name']]
        assert got['centerFreq'] == 4.65 and abs(got['sf'] - SF) < 1e-4
        ppm = _peak_ppm(got['fid'], got['sw'], got['sf'], centre=4.65)
        assert abs(ppm - LINES[core['name']][0]) < 0.01, (fmt, core['name'], ppm)
    if fmt == 'basis':
        text = open(written[0]).read()
        assert text.count('ISHIFT = 0') == len(basis)


def test_an_lcmodel_set_given_its_nucleus_keeps_its_lines(tmp_path):
    """A .BASIS states no nucleus; given 31P after reading (fill_missing), its lines stay where
    they are: it states the 4.65 ppm it is read at, so FSL-MRS gets it at 31P's 0 ppm."""
    basis = _set()
    written = write_basis(basis, 'lcmodel', 'basis', str(tmp_path / 'lcm'))
    read = load_basis(written, detect_format(written)['format'])
    fill_missing(read, {'nucleus': '31P'})
    again = write_basis(read, 'fsLmrs', 'default', str(tmp_path / 'fsl'))
    back = {b['name']: b for b in load_basis(again, detect_format(again)['format'])}

    assert set_nucleus(list(back.values())) == '31P'
    for name, ppms in LINES.items():
        assert abs(_peak_ppm(back[name]['fid'], back[name]['sw'], back[name]['sf']) - ppms[0]) < 0.01


def test_jmrui_states_31p_as_jmrui_does_and_reads_it_back(tmp_path):
    """TypeOfNucleus 2 and a 31P field, as jMRUI's own 31P export (spec2nii's
    P31rest_proc_jmrui.txt: TypeOfNucleus 2E0, 51.707 MHz, 3 T); the FID at 0 ppm."""
    basis = _set()
    written = write_basis(basis, 'jmrui', 'default', str(tmp_path))
    header = dict(line.split(': ', 1) for line in open(written[0]).read().split('\n') if ': ' in line)

    assert float(header['TypeOfNucleus']) == 2 and abs(float(header['MagneticField']) - B0) < 1e-6
    assert abs(float(header['TransmitterFrequency']) - SF * 1e6) < 1
    back = {b['name']: b for b in load_basis(written, detect_format(written)['format'])}
    for core in basis:
        assert back[core['name']]['nucleus'] == '31P'
        assert np.allclose(back[core['name']]['fid'], core['fid'], atol=1e-9)


def test_a_jmrui_file_stating_code_0_with_a_31p_field_is_31p(tmp_path):
    """FID-A's io_writejmrui writes TypeOfNucleus 0 for any nucleus: its frequency and field
    still say 31P, as spec2nii reads them; a 1H file stays unnamed, as before."""
    from readers.read_jmrui import read_jmrui_file
    path = write_basis(_set()[:1], 'jmrui', 'default', str(tmp_path))[0]
    text = open(path).read().replace('TypeOfNucleus: 2.000000E+00', 'TypeOfNucleus: 0.000000E+00')
    open(path, 'w').write(text)
    assert read_jmrui_file(path)['nucleus'] == '31P'

    proton = write_basis([dict(_set()[0], nucleus='1H', sf=297.9)], 'jmrui', 'default',
                         str(tmp_path / 'h'))[0]
    assert 'TypeOfNucleus: 0.000000E+00' in open(proton).read()
    assert read_jmrui_file(proton)['nucleus'] is None


def test_jmrui_refuses_a_nucleus_whose_code_is_not_known(tmp_path):
    with pytest.raises(ValueError, match='no TypeOfNucleus is known for 13C'):
        write_basis(_set('13C'), 'jmrui', 'default', str(tmp_path))
