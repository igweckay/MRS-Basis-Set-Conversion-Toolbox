"""
core/write.py
Basis Set Converter — writing a basis set

Writes basis functions with the writer for the tool chosen, as core.formats lists the
tools and their output formats.
Used by the GUI (screen4_convert.py) and by scripts, without a GUI.
"""

import os


def write_basis(basis_list, tool_id, out_fmt, outdir, te=None, seq=None, add_mm=False,
                progress=None, mrssim_config=None):
    """
    Write basis functions using the appropriate writer.

    Parameters
    ----------
    basis_list : list of core struct dicts
    tool_id    : str, a tool's 'id' in core.formats.ALL_TOOLS
    out_fmt    : str, one of that tool's format ids, or 'default'
    outdir     : str, the output folder
    te         : float or None, echo time in ms; if None, the one the set states, and where a
                 format needs one and the set states none, 30
    seq        : str or None, sequence name ('unedited' if None)
    add_mm     : bool, Osprey only: add Osprey's MM and lipids, as fit_makeBasis's addMMFlag
    progress   : callable or None, VeSPA, GAVA, MIDAS, PyAMARES and OXSA only: progress(text, sub)
                 as each metabolite's lines are fitted (screen 4 lists them as steps)
    mrssim_config : dict or None, MRS-Sim only: header fields the basis set does not carry
                 (centerFreq, B0, vendor, basis_set_software), as writers.write_mrssim takes them

    Returns
    -------
    list of str, the paths written

    An Osprey set's H2O is for Osprey's water-reference fit only: it is written to an Osprey .mat
    and left out of every other format, Osprey's .BASIS and NIfTI-MRS among them, as Osprey's own
    exporters leave it out (io_writelcmBASIS, io_writeTarquinBASIS).
    """
    if tool_id != 'osprey' or out_fmt in ('basis', 'nifti'):
        basis_list = [b for b in basis_list if not b.get('water_ref')]
    given_te = te
    if te is not None:                     # the echo time given, in every format that holds one
        basis_list = [dict(b, te=te) for b in basis_list]
    stated_te = te if te is not None else next((b['te'] for b in basis_list if b.get('te')), None)
    te  = stated_te or 30.0
    seq = seq or 'unedited'

    if tool_id == 'lcmodel':
        from writers.write_lcmodel import write_lcmodel
        result = write_lcmodel(basis_list, outdir,
                               mode=out_fmt if out_fmt in ('raw','basis','both') else 'both',
                               te=given_te, seq=seq)
        paths = result.get('raw_files', []) + \
                ([result['basis_file']] if 'basis_file' in result else [])
        return paths

    if tool_id in ('spant', 'abfit'):
        # spant and ABfit read LCModel's .BASIS (recommended) and .raw, and NIfTI-MRS
        if out_fmt == 'nifti':
            from writers.write_niftimrs import write_niftimrs
            return write_niftimrs(basis_list, outdir, te=stated_te)
        from writers.write_lcmodel import write_lcmodel
        result = write_lcmodel(basis_list, outdir,
                               mode='raw' if out_fmt == 'raw' else 'basis',
                               te=given_te, seq=seq)
        return result.get('raw_files', []) + \
               ([result['basis_file']] if 'basis_file' in result else [])

    if tool_id == 'tarquin':
        from writers.write_lcmodel import write_lcmodel
        result = write_lcmodel(basis_list, outdir, mode='basis', te=given_te, seq=seq)
        return [result.get('basis_file', '')]

    if tool_id == 'osprey':              # Osprey fits 1H only, whichever file it reads
        from writers.centre import only_1h
        only_1h(basis_list, 'Osprey')
        from writers.write_osprey import write_osprey
        out_file = os.path.join(outdir, 'basis.mat')
        if out_fmt == 'nifti':
            from writers.write_niftimrs import write_niftimrs
            return write_niftimrs(basis_list, outdir, te=stated_te)
        if out_fmt == 'basis':
            from writers.write_lcmodel import write_lcmodel
            result = write_lcmodel(basis_list, outdir, mode='basis', te=given_te, seq=seq)
            return [result.get('basis_file', '')]
        write_osprey(basis_list, out_file, add_mm=add_mm, te=float(te or 30))
        return [out_file]

    if tool_id == 'fsLmrs':
        from writers.write_fsLmrs import write_fsLmrs_folder
        return write_fsLmrs_folder(basis_list, outdir)

    if tool_id == 'inspector':
        from writers.write_inspector import write_inspector
        out_file = os.path.join(outdir, 'basis.mat')
        write_inspector(basis_list, out_file)
        return [out_file]

    if tool_id in ('jmrui', 'quest', 'nmbscope', 'aqses'):
        from writers.write_jmrui import write_jmrui_folder
        return write_jmrui_folder(basis_list, outdir)

    if tool_id == 'niftimrs':
        from writers.write_niftimrs import write_niftimrs
        return write_niftimrs(basis_list, outdir, te=stated_te)

    if tool_id == 'marss':               # MARSS simulates 1H only, whichever file it writes
        from writers.centre import only_1h
        only_1h(basis_list, 'MARSS')
        from writers.write_marss import (write_marss_folder,
                                          write_marss_combined)
        from writers.write_lcmodel import write_lcmodel_raw_folder
        if out_fmt == 'mat_combined':
            out_file = os.path.join(outdir, 'basis_combined.mat')
            write_marss_combined(basis_list, out_file)
            return [out_file]
        if out_fmt == 'raw':
            return write_lcmodel_raw_folder(basis_list, outdir)
        return write_marss_folder(basis_list, outdir)

    if tool_id == 'mrscloud':
        from writers.write_mrscloud import write_mrscloud_folder
        return write_mrscloud_folder(basis_list, outdir)

    if tool_id == 'mrssim':
        from writers.write_mrssim import write_mrssim
        out_file = os.path.join(outdir, 'basis_mrssim.mat')
        config = {'TE': stated_te, 'pulse_sequence': seq}
        config.update({k: v for k, v in (mrssim_config or {}).items() if v is not None})
        write_mrssim(basis_list, out_file, config=config)
        return [out_file]

    if tool_id in ('fida', 'fida_fit', 'spinach'):
        from writers.write_fida import write_fida_folder
        return write_fida_folder(basis_list, outdir)

    # VeSPA's priors, VeSPA-Simulation's GAVA and MIDAS exports, PyAMARES' and OXSA's priors: the
    # echo time given or stated, as for every format; the comment of a set stating none says so
    # (VeSPA's <seqte> needs a number, so VeSPA gets the 30 ms default)

    if tool_id == 'oxsa':
        from writers.write_oxsa import pk_name, write_oxsa
        out_file = os.path.join(outdir, pk_name(basis_list) + '.m')     # the function's own name
        write_oxsa(basis_list, out_file, seqte=stated_te, progress=progress)
        return [out_file]

    if tool_id == 'pyamares':
        from writers.write_pyamares import write_pyamares
        out_file = os.path.join(outdir, 'pyamares_priors.csv')
        write_pyamares(basis_list, out_file, seqte=stated_te, progress=progress)
        return [out_file]

    if tool_id == 'midas':
        from writers.write_midas import write_midas
        out_file = os.path.join(outdir, 'midas_priors.xml')
        write_midas(basis_list, out_file, seqte=stated_te, progress=progress)
        return [out_file]

    if tool_id == 'gava':
        from writers.write_gava import write_gava
        out_file = os.path.join(outdir, 'gava_priors.txt')
        write_gava(basis_list, out_file, seqte=stated_te, progress=progress)
        return [out_file]

    if tool_id in ('vespa_analysis', 'vespa_gen2'):
        from writers.write_vespa import write_vespa
        out_file = os.path.join(outdir, 'vespa_priors.xml')
        write_vespa(basis_list, out_file, seqte=te, progress=progress)
        return [out_file]

    if tool_id in ('jet', 'spinwizard'):
        from writers.write_spinwizard import write_spinwizard
        return write_spinwizard(basis_list, outdir)

    if tool_id == 'profit':
        from writers.write_profit import write_profit
        out_file = os.path.join(outdir, 'profit_struct.mat')
        write_profit(basis_list, out_file)
        return [out_file]

    raise RuntimeError(f"No writer available for tool: {tool_id}")
