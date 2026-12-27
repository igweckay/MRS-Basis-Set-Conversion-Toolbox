"""
writers/centre.py
Basis Set Converter — the ppm centre a basis is written for

Formats that store no ppm reference are read at a fixed one: 4.65 ppm for 1H, where LCModel
reads a .BASIS (before the ISHIFT one may state), FSL-MRS's nucleus default (for its .json
and NIfTI-MRS), the centre jMRUI, INSPECTOR,
ProFit, MARSS and SpinWizard are read at and the ppm axis the FID-A and MRSCloud writers
store. A basis function stating another (centerFreq, e.g. 3.0 ppm in Osprey's own basis
sets) is shifted by the difference before it is written, so its peaks stay at their ppm.
A ppmCalib is not a centre: MARSS and SpinWizard files state 4.675, but their functions are
at 4.65 (read there, NAA is at 2.008 ppm, creatine at 3.027 and 3.913, choline at 3.185).
Used by write_lcmodel, write_niftimrs, write_fsLmrs, write_jmrui, write_fida, write_mrscloud,
write_inspector, write_profit, write_marss, write_spinwizard and write_osprey (at the centre it states),
and, through at_centre, by the writers of prior knowledge (MIDAS, GAVA, VeSPA, PyAMARES, OXSA).
Another nucleus has its own centre: a basis function's 'nucleus' (1H when it states none) picks
it from CENTRES, the ppm at 0 Hz FSL-MRS and the NIfTI-MRS tools take for a nucleus
(fsl_mrs/utils/constants.py PPM_SHIFT; 0 ppm for 31P, where FID-A's io_loadspec_twix and
VeSPA's DEFAULT_XNUCLEI_CENTER_PPM put it too). Formats whose tools fit 1H only refuse
another nucleus (only_1h) rather than write a set they would read at the wrong ppm.
"""

import numpy as np

# the ppm at 0 Hz of a format that states none, per nucleus (FSL-MRS's PPM_SHIFT)
CENTRES = {'1H': 4.65, '2H': 4.8, '13C': 0.0, '31P': 0.0}
CENTRE = CENTRES['1H']
# gyromagnetic ratios in MHz/T: FSL-MRS's GYRO_MAG_RATIO, with 1H at the 42.577 used throughout
GAMMA = {'1H': 42.577, '2H': 6.536, '13C': 10.7084, '31P': 17.235}


def nucleus_of(core):
    """A basis function's nucleus as CENTRES names it: '1H' when it states none."""
    stated = str(core.get('nucleus') or '1H').strip().upper()
    for name in CENTRES:
        if stated in (name.upper(), name[-1:] + name[:-1], name[-1:].upper() + name[:-1]):
            return name
    raise ValueError(f"Unknown nucleus '{core.get('nucleus')}': one of {', '.join(CENTRES)}.")


def field_of(core):
    """The field in T that a basis function's sf (MHz) is at, for its nucleus; None without an sf
    or for a nucleus CENTRES does not list."""
    try:
        return float(core['sf']) / GAMMA[nucleus_of(core)] if core.get('sf') else None
    except ValueError:
        return None


def set_nucleus(basis_list):
    """The one nucleus of a basis set ('1H' when it states none); a set mixing nuclei raises."""
    found = {nucleus_of(core) for core in basis_list} or {'1H'}
    if len(found) > 1:
        raise ValueError(f"A basis set holds one nucleus; this one mixes {', '.join(sorted(found))}.")
    return found.pop()


def only_1h(basis_list, fmt):
    """Raise for a set of another nucleus: `fmt`'s tool fits 1H only, or its files cannot
    say where another nucleus' ppm are."""
    nucleus = set_nucleus(basis_list)
    if nucleus != '1H':
        raise ValueError(f"{fmt} is written for 1H only; this basis set is {nucleus}.")


def fid_at_centre(core, centre=None):
    """
    The FID referenced to `centre` (None: its nucleus' centre, CENTRES): shifted by the
    difference from the centre the basis function states (centerFreq); one stating none is at
    its nucleus' centre (4.65 for 1H, so a 1H function stating none is taken as it is there).
    """
    own    = CENTRES[nucleus_of(core)]
    centre = own if centre is None else centre
    fid    = np.asarray(core['fid']).ravel()
    stated = core.get('centerFreq')
    stated = own if stated is None else stated
    if float(stated) == centre:
        return fid
    t = np.arange(len(fid)) / float(core['sw'])
    return fid * np.exp(2j * np.pi * (float(stated) - centre) * float(core['sf']) * t)


def at_centre(basis_list):
    """
    The basis set referenced to each function's nucleus' centre, for writers that read peaks
    off its spectrum: each function stating another centre shifted (fid_at_centre) and then
    stating none. A set stating none, or only a ppmCalib, is left as it is.
    """
    return [core if core.get('centerFreq') is None else
            dict(core, fid=fid_at_centre(core), centerFreq=None) for core in basis_list]
