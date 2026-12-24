# Sample Dataset

A single-voxel in vivo acquisition and its water reference, provided so that a
basis set converted with this toolbox can be tested on real data rather than on
the basis set alone. A conversion that loads without error may still be wrong in
a way only a fit will show: a flipped phase, a shifted ppm reference, or a
metabolite written under a name the fitting program silently ignores.

| File | Contents |
|---|---|
| `sub-05_ses-01_PAR.nii.gz` | Water-suppressed metabolite spectrum |
| `sub-05_ses-01_PAR_Water.nii.gz` | Unsuppressed water reference, same voxel |

## Acquisition

| Parameter | Value |
|---|---|
| Sequence | sLASER, single voxel, parietal |
| Echo time | 26 ms |
| Repetition time | 2 s |
| Spectrometer frequency | 123.2618 MHz (3 T, <sup>1</sup>H) |
| Spectral width | 4000 Hz (0.25 ms dwell) |
| Points | 2048, complex |
| Averages | Already combined |

Converted from Philips PAR/REC with spec2nii 0.8.7, then conjugated with
FSL-MRS 2.3.1 (`nifti_mrs_proc.conjugate`) so the spectrum runs in the
conventional direction. Both files carry the full NIfTI-MRS header extension,
so no parameters need to be supplied by hand.

## Using the data

Three of the fitting programs this toolbox targets read NIfTI-MRS directly:

- **FSL-MRS** — native format, pass the files to `fsl_mrs` as they are.
- **Osprey** — set `vendor = 'NIfTI-MRS'` in the job file; see `exampledata/nifti-mrs/jobNIfTIMRS.m` in the Osprey distribution.
- **spant** — `read_mrs(path, format = "nifti")`, or let the extension be guessed.

For the others, `spec2nii` and the FSL-MRS command line tools will export to the
format each one expects. LCModel and TARQUIN both need a RAW file.

A worked check is to convert one basis set to two formats, fit this spectrum
with both, and compare the metabolite ratios. Agreement between programs is not
expected to be exact, as each uses its own baseline model and fitting range, but
a converted basis set that is correct in one format and broken in another will
show up plainly.

## Provenance

The files are de-identified. The NIfTI-MRS headers hold acquisition parameters
only, with no patient name, identifier, institution or acquisition date, and the
`sub-05_ses-01` filename is a study-internal label.

Nothing in the toolbox code or test suite reads this folder; the data is here for
users, not for the automated tests.
