"""
writers/write_mrssim.py
Basis Set Converter — MRS-Sim writer

Assembles a list of core struct dicts into the internal .mat format consumed
by MRS-Sim (see MRS-Sim/src/aux/process_basis_functions.py: main() /
build_header_fields() / assign_fid()):

    mdict = {
        'metabolites': {name: {'fid': (1, 2, N) real/imag stack,
                                'min': 0.0, 'max': 1.0}, ...},
        'header': {
            'spectralwidth'     : float, Hz
            'carrier_frequency' : float, MHz
            'Ns'                : int, number of complex points
            't'                 : (Ns,) time axis, s
            'centerFreq'        : float, ppm  (spectral reference, e.g. 4.65)
            'B0'                : float, Tesla
            'TE'                : float, ms
            'pulse_sequence'    : str
            'vendor'            : str
            'basis_set_software': str
            'ppm'               : (1, Ns) ppm axis
        }
    }

Fields the core struct does NOT carry and that MRS-Sim's header needs:
    centerFreq (ppm), vendor, and basis_set_software. These must be supplied
    via `config` / keyword arguments (vendor and centerFreq also have
    dedicated parameters); sensible defaults are used otherwise and a
    warning is printed. See the ALERT block below for exact behaviour.

Entry point:
    write_mrssim(basis_list, outpath, config=None, vendor='unspecified',
                 centerFreq=0.0, **kwargs)
"""

import os
import numpy as np
import scipy.io as sio

from collections import OrderedDict

if __name__ == '__main__':                    # run as a script: find the writers package
    import sys
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from writers.centre import only_1h


# Larmor frequency of 1H, MHz/T. This toolbox assumes 1H throughout (see
# screen3_params.py and write_osprey.py), so B0 is derived from sf with
# this single constant rather than a per-nucleus gyromagnetic ratio table.
GAMMA_1H = 42.577


def _alert(msg):
    print(f"\n  [ALERT] [mrssim] {msg}")


def _fid_to_stack(fid):
    """Return a (1, 2, N) array with rows [real, imag], matching MRS-Sim's
    internal fid_to_stack() convention."""
    fid = np.squeeze(np.asarray(fid))
    return np.expand_dims(np.stack([fid.real, fid.imag], axis=0), axis=0)


def _pick(cfg, key, default):
    """Return cfg[key] if present and not None, else default."""
    val = cfg.get(key)
    return val if val is not None else default


def write_mrssim(basis_list, outpath, config=None, vendor='unspecified',
                 centerFreq=0.0, **kwargs):
    """
    Assemble and save an MRS-Sim-ready .mat file.

    Parameters
    ----------
    basis_list : list of core struct dicts
        Each dict must have: fid, sw, sf, n, name. sw is in Hz, sf is in
        MHz (Larmor frequency), matching every reader in this package.
    outpath    : str, full path for the output .mat file
    config     : dict, optional
        Values here take precedence over `vendor`/`centerFreq`/`kwargs` and
        over defaults. Recognized keys: centerFreq (ppm), B0 (Tesla),
        TE (ms), pulse_sequence, vendor, basis_set_software.
    vendor     : str, scanner vendor, e.g. 'Siemens', 'GE', 'Philips'.
        Defaults to 'unspecified' — not recoverable from any basis-set
        format read by this toolbox.
    centerFreq : float, ppm. Spectral reference offset. Defaults to 0 ppm —
        not recoverable from any basis-set format read by this toolbox.
    **kwargs
        Same keys as `config` (B0, TE, pulse_sequence, basis_set_software),
        used when `config` is not given or is missing a key. Also accepts
        `sim_software` as an alias for `basis_set_software`.

    Returns
    -------
    str : path to the written .mat file

    Notes
    -----
    basis_set_software cannot be recovered from the core struct — it is not
    part of any basis-set file format read by this toolbox. If not
    supplied, it defaults to 'unspecified' and an [ALERT] is printed.

    TE and pulse_sequence are taken from the core struct's 'te' / 'seq'
    fields when present (these are populated by screen3_params.py when the
    user fills them in), otherwise from config/kwargs, otherwise defaulted.

    B0 is derived from sf assuming 1H (this toolbox does not support other
    nuclei — see screen3_params.py / write_osprey.py) unless B0 is supplied
    directly.
    """
    only_1h(basis_list, 'MRS-Sim')
    outpath = os.path.abspath(outpath)
    os.makedirs(os.path.dirname(outpath) or '.', exist_ok=True)

    if not basis_list:
        raise RuntimeError("basis_list is empty")

    cfg = dict(kwargs)
    if config:
        cfg.update(config)

    ############# Reference acquisition parameters (from first entry) #####
    first = basis_list[0]
    sw    = float(first['sw'])
    sf    = float(first['sf'])         # MHz

    for core in basis_list[1:]:
        if float(core['sw']) != sw or float(core['sf']) != sf:
            _alert(
                "Metabolites have inconsistent sw/sf across the basis set "
                f"(first: sw={sw} Hz, sf={sf} MHz; '{core.get('name')}': "
                f"sw={core.get('sw')} Hz, sf={core.get('sf')} MHz). "
                "The header will use the first metabolite's values."
            )
            break

    ns = int(first.get('n') or len(np.asarray(first['fid']).ravel()))
    dt = 1.0 / sw if sw else 1e-4

    ############# Fields not present in the core struct ###################
    B0 = _pick(cfg, 'B0', None)
    if B0 is None:
        B0 = sf / GAMMA_1H
        _alert(
            f"B0 not supplied — derived as {B0:.4f} T from sf={sf} MHz "
            "assuming 1H (this toolbox does not support other nuclei). "
            "Pass B0= explicitly if this is wrong."
        )

    center_freq = _pick(cfg, 'centerFreq', centerFreq)
    if center_freq == 0.0:
        _alert(
            "centerFreq not supplied — defaulting to 0 ppm. This value is "
            "not recoverable from any basis-set format read by this "
            "toolbox; pass centerFreq= explicitly if your reference is "
            "different."
        )

    vendor = _pick(cfg, 'vendor', vendor) or 'unspecified'
    if vendor == 'unspecified':
        _alert(
            "vendor not supplied — defaulting to 'unspecified'. "
            "Pass vendor= explicitly (e.g. 'Siemens', 'GE', 'Philips')."
        )

    basis_set_software = _pick(cfg, 'basis_set_software', None) or cfg.get('sim_software')
    if not basis_set_software:
        basis_set_software = 'unspecified'
        _alert(
            "basis_set_software not supplied — defaulting to 'unspecified'. "
            "Pass basis_set_software= explicitly (e.g. 'MARSS', 'FID-A')."
        )

    te = first.get('te')
    if te is None:
        te = _pick(cfg, 'TE', None)
    if te is None:
        te = 30.0
        _alert(f"TE not found on the core struct or in config — defaulting to {te} ms.")
    te = float(te)

    pulse_sequence = first.get('seq') or _pick(cfg, 'pulse_sequence', None)
    if not pulse_sequence:
        pulse_sequence = 'unspecified_sequence'
        _alert(
            "pulse_sequence not found on the core struct or in config — "
            f"defaulting to '{pulse_sequence}'."
        )

    ############# Build header (mirrors build_header_fields()) ############
    t   = np.arange(0, dt * ns, dt)
    ppm = np.expand_dims(
        np.linspace(start=-0.5 * sw / sf, stop=0.5 * sw / sf, num=ns) + center_freq,
        axis=0,
    )

    header = {
        'spectralwidth'      : sw,
        'carrier_frequency'  : sf,
        'Ns'                 : ns,
        't'                  : t,
        'centerFreq'         : center_freq,
        'B0'                 : float(B0),
        'TE'                 : te,
        'pulse_sequence'     : pulse_sequence,
        'vendor'             : vendor,
        'basis_set_software' : basis_set_software,
        'ppm'                : ppm,
    }

    ############# Build metabolites (mirrors assign_fid()) ################
    metabolites = OrderedDict()
    for core in basis_list:
        name = core['name'].lower()
        metabolites[name] = {
            'fid': _fid_to_stack(core['fid']),
            'min': 0.0,
            'max': 1.0,
        }

    ############# Save #####################################################
    sio.savemat(outpath, {'metabolites': metabolites, 'header': header})

    print(f"\n  Exported MRS-Sim .mat to: {outpath}")
    print(f"  {len(metabolites)} metabolite(s)  sw={sw:.1f} Hz  sf={sf:.4f} MHz  "
          f"B0={B0:.3f} T  Ns={ns}")
    return outpath


############# Command line usage #############
if __name__ == '__main__':
    import sys
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

    if len(sys.argv) < 3:
        print("Usage: python write_mrssim.py <input_folder_or_file> <output_file.mat> "
              "[vendor] [pulse_sequence] [centerFreq] [B0] [TE] [basis_set_software]")
        print()
        print("Example:")
        print("  python write_mrssim.py /path/to/marss_folder /path/to/basis.mat "
              "Siemens PRESS 4.65 3.0 30 MARSS")
        sys.exit(1)

    input_path = sys.argv[1]
    outpath    = sys.argv[2]
    cli = {}
    if len(sys.argv) > 3: cli['vendor']              = sys.argv[3]
    if len(sys.argv) > 4: cli['pulse_sequence']       = sys.argv[4]
    if len(sys.argv) > 5: cli['centerFreq']           = float(sys.argv[5])
    if len(sys.argv) > 6: cli['B0']                   = float(sys.argv[6])
    if len(sys.argv) > 7: cli['TE']                   = float(sys.argv[7])
    if len(sys.argv) > 8: cli['basis_set_software']   = sys.argv[8]

    from readers.read_marss import read_marss_file, read_marss_folder

    if os.path.isdir(input_path):
        print(f"Reading folder: {input_path}")
        basis_list = read_marss_folder(input_path)
    elif os.path.isfile(input_path):
        print(f"Reading file: {input_path}")
        basis_list = [read_marss_file(input_path)]
    else:
        print(f"Error: {input_path} is not a valid file or folder")
        sys.exit(1)

    print(f"Loaded {len(basis_list)} metabolites")
    print()

    write_mrssim(basis_list, outpath, config=cli)
