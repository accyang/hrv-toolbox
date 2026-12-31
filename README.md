# HRV toolbox — heart rate variability for MATLAB and Python

| | |
|---|---|
| Version | 1.0.0 |
| Released | 25 December 2026 |
| From | Laboratory of Precision Psychiatry, National Yang Ming Chiao Tung University and Taipei Veterans General Hospital — <https://precisionpsychiatry.org/> |
| Source | <https://github.com/accyang/hrv-toolbox> |
| Web page | <https://precisionpsychiatry.org/tools/heart-rate-variability/> |
| Licence | BSD 3-Clause ([LICENSE](LICENSE)) |
| Cite as | See [How to cite](#how-to-cite) |

The toolbox cleans a series of RR intervals and computes the standard indices
of heart rate variability (HRV): time domain, frequency domain, Poincaré plot
and detrended fluctuation analysis. It is written in MATLAB and in Python, with
the same function names and the same results in both.

It starts from RR intervals in **milliseconds**. It does not detect R waves in
an ECG.

## Functions

| Function | What it returns |
|---|---|
| `rroutlier(rr)` | The series with outliers and ectopic beats replaced, and the fraction of intervals kept |
| `meanhr(rr)` | Mean heart rate, beats per minute |
| `sdrr(rr)` | SDNN: standard deviation of the intervals |
| `sdann(rr)` | SDANN: standard deviation of the 5-minute averages |
| `rmssd(rr)` | RMSSD: root mean square of successive differences |
| `sdsd(rr)` | SDSD: standard deviation of successive differences |
| `pnnx(rr, x)` | pNNx: percentage of successive differences above `x` ms (pNN50, pNN20) |
| `sd1(rr)`, `sd2(rr)` | Short and long axis of the Poincaré plot |
| `hrv_psd(rr)` | Total, VLF, LF and HF power and LF/HF |
| `hrv_dfa(rr)` | Scaling exponents α, α1, α2 of detrended fluctuation analysis |
| `hrv_summary(rr)` | All of the above for one recording, after cleaning |

## Install

**MATLAB.** Add the `matlab` folder to the path. No other toolbox is needed.
The code is written for R2016b or later and was tested on R2026a.

```matlab
addpath('path/to/hrv-toolbox/matlab');
```

**Python.** Install from the toolbox folder. Python 3.9 or later and NumPy are
required.

```bash
pip install .             # NumPy only
pip install ".[spline]"   # also installs SciPy, for spline interpolation in hrv_psd
```

**Entropy.** `hrv_summary` also reports sample entropy and multiscale entropy
when the [msentropy toolbox](https://github.com/accyang/msentropy) is
installed (on the MATLAB path, or as a Python package). Without it those three
values are NaN.

## Quick start

MATLAB:

```matlab
rr = load('subject01.txt');              % one RR interval in ms per line

[rrf, valid] = rroutlier(rr);            % clean; valid is the fraction kept
sdnn  = sdrr(rrf);
pnn50 = pnnx(rrf, 50);
[tp, vlf, lf, hf, ratio] = hrv_psd(rrf, 'Segment', 300);   % 5-minute segments
[alpha, alpha1, alpha2]  = hrv_dfa(rrf);

s = hrv_summary(rr, 'Segment', 300);     % cleans, then computes everything
```

Python:

```python
import numpy as np
from hrvtoolbox import rroutlier, sdrr, pnnx, hrv_psd, hrv_dfa, hrv_summary

rr = np.loadtxt("subject01.txt")         # one RR interval in ms per line

rrf, valid = rroutlier(rr)               # clean; valid is the fraction kept
sdnn = sdrr(rrf)
pnn50 = pnnx(rrf, 50)
tp, vlf, lf, hf, ratio = hrv_psd(rrf, segment=300)          # 5-minute segments
alpha, alpha1, alpha2 = hrv_dfa(rrf)

s = hrv_summary(rr, segment=300)         # a dictionary with every index
```

Two examples are included for each language: `demo_hrv` (a simulated recording
with and without artefacts) and `batch_rr_files` (a table of indices for a
folder of recordings).

## Settings used in the laboratory's studies

| Setting | Value | In this toolbox |
|---|---|---|
| Frequency bands | VLF 0.003-0.04 Hz, LF 0.04-0.15 Hz, HF 0.15-0.40 Hz | built in |
| Resampling | 4 Hz | default |
| Long recordings | spectra of 5-minute or 30-minute segments, averaged | `'Segment', 300` or `1800` |
| Spectral power | natural logarithm before statistics | take `log` of the output |
| Detrended fluctuation analysis | α1 over 4-11 beats, α2 above 11 beats | default: α2 over 12-37 beats |
| Entropy | *m* = 2, *r* = 0.15 | default of `hrv_summary` |

The source of each row, and the indices reported by every study, are in
[docs/PUBLICATIONS.md](docs/PUBLICATIONS.md). Definitions and the choices built
into the functions are in [docs/METHODS.md](docs/METHODS.md).

## Two things to know before you use it

**Look at the fraction of intervals kept.** `rroutlier` replaces intervals
outside 300-1800 ms and intervals that differ from a moving median by more than
20%. It assumes sinus rhythm: in atrial fibrillation it replaces a large share
of the beats. A recording with a low fraction should be inspected or left out.
A stretch of noise at the very start or end of a recording cannot be filled;
`hrv_summary` leaves it out and reports the number of intervals it analysed.

**Straight-line interpolation lowers HF power.** By default `hrv_psd` resamples
the series by joining the beats with straight lines, as the laboratory's
earlier scripts did. This smooths fast rhythms: with a mean interval of 800 ms
the power of a rhythm at 0.25 Hz is underestimated by 23%, and by more at
slower heart rates. With `'Interp', 'spline'` (`interp="spline"` in Python) the
loss is 1%. In the recordings of healthy adults used for validation, whose mean
interval is about 1000 ms, the spline gave 44% to 53% more HF power. The
default is kept so that numbers stay comparable with earlier analyses; use the
spline for new work in which the size of HF power matters, and do not mix the
two methods in one study.

## If you used the laboratory's earlier scripts

- `rroutlier`, `meanhr`, `sdrr`, `rmssd`, `sdsd`, `pnnx`, `sd1`, `sd2` and
  `hrv_psd` keep their names and arguments and give the same values: identical
  bit for bit in every comparison made for this release.
- `hrv_psd` no longer needs the Signal Processing Toolbox.
- `hrv_all` is replaced by `hrv_summary`; see [CHANGELOG.md](CHANGELOG.md) for
  what was not carried over.
- Remove the old folder from the MATLAB path so that the old files do not
  shadow the new ones.

## Validation

Release 1.0.0 was run next to the laboratory's earlier scripts on 92 recorded
RR series (5.07 million intervals). The cleaned series and all 1,196
time-domain, Poincaré and spectral values were identical bit for bit. The
MATLAB and Python versions gave identical cleaned series, and indices that
differ by no more than 8 × 10⁻¹⁴. Independent code gave the same answers: the
time-domain function of the mhrv toolbox, the spectral estimates of SciPy, and
the third-party code for detrended fluctuation analysis that the earlier
scripts called.

Details, and what was not tested, are in
[docs/VALIDATION.md](docs/VALIDATION.md). To run the self-tests:

```matlab
addpath('path/to/hrv-toolbox/matlab/tests');
run_tests
```

```bash
cd python
python -m unittest discover -s tests
```

## How to cite

Please cite the definitions of the indices you report, and name the toolbox and
its version so that others can reproduce your analysis.

The indices:

- Task Force of the European Society of Cardiology and the North American
  Society of Pacing and Electrophysiology. Heart rate variability: standards
  of measurement, physiological interpretation and clinical use.
  *Circulation*. 1996;93(5):1043-1065.
  [doi:10.1161/01.CIR.93.5.1043](https://doi.org/10.1161/01.CIR.93.5.1043)
- Detrended fluctuation analysis: Peng CK, Havlin S, Stanley HE, Goldberger
  AL. Quantification of scaling exponents and crossover phenomena in
  nonstationary heartbeat time series. *Chaos*. 1995;5(1):82-87.
  [doi:10.1063/1.166141](https://doi.org/10.1063/1.166141)
- Poincaré plot: Brennan M, Palaniswami M, Kamen P. Do existing measures of
  Poincaré plot geometry reflect nonlinear features of heart rate
  variability? *IEEE Trans Biomed Eng*. 2001;48(11):1342-1347.
  [doi:10.1109/10.959330](https://doi.org/10.1109/10.959330)
- pNNx: Mietus JE, Peng CK, Henry I, Goldsmith RL, Goldberger AL. The pNNx
  files: re-examining a widely used heart rate variability measure. *Heart*.
  2002;88(4):378-380.
  [doi:10.1136/heart.88.4.378](https://doi.org/10.1136/heart.88.4.378)

The toolbox:

> Yang AC. HRV toolbox: heart rate variability indices for MATLAB and Python,
> version 1.0.0. Laboratory of Precision Psychiatry, National Yang Ming Chiao
> Tung University and Taipei Veterans General Hospital; 2026.
> https://precisionpsychiatry.org/tools/

If you follow the laboratory's settings, please also cite the laboratory's
work that describes them:

- Time and frequency domain in 24-hour recordings: Chen SP, Yang AC, Fuh JL,
  Wang SJ. Autonomic dysfunction in reversible cerebral vasoconstriction
  syndromes. *J Headache Pain*. 2013;14(1):94.
  [doi:10.1186/1129-2377-14-94](https://doi.org/10.1186/1129-2377-14-94)
- Resampling and 5-minute segments: Lu DY, Yang AC, Cheng HM, Lu TM, Yu WC, et
  al. Heart rate variability is associated with exercise capacity in patients
  with cardiac syndrome X. *PLoS One*. 2016;11(1):e0144935.
  [doi:10.1371/journal.pone.0144935](https://doi.org/10.1371/journal.pone.0144935)
- Detrended fluctuation analysis: Ko FY, Yang AC, Tsai SJ, Zhou Y, Xu LM.
  Physiologic and laboratory correlates of depression, anxiety, and poor sleep
  in liver cirrhosis. *BMC Gastroenterol*. 2013;13:18.
  [doi:10.1186/1471-230X-13-18](https://doi.org/10.1186/1471-230X-13-18)

A machine-readable citation is in [CITATION.cff](CITATION.cff).

## Licence

Copyright 2026 National Yang Ming Chiao Tung University and Taipei Veterans
General Hospital. The toolbox is released under the
[BSD 3-Clause License](LICENSE): it may be used, changed and redistributed, in
source or binary form and for any purpose, provided that the copyright notice
and the licence text are kept. The names of the copyright holders and
contributors may not be used to promote derived products without permission.

All code in this release was written for it. No third-party code is included.

## Contact

Questions and bug reports: <https://precisionpsychiatry.org/contact/>

## Contents

```
README.md  LICENSE  CITATION.cff  CHANGELOG.md  VERSION  pyproject.toml
matlab/      rroutlier.m  meanhr.m  sdrr.m  sdann.m  rmssd.m  sdsd.m  pnnx.m
             sd1.m  sd2.m  hrv_psd.m  hrv_dfa.m  hrv_summary.m
             private/  examples/  tests/
python/      src/hrvtoolbox/  examples/  tests/
testdata/    test signals and reference values shared by both languages
docs/        METHODS.md  PUBLICATIONS.md  VALIDATION.md
```
