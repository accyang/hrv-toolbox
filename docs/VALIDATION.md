# Validation of release 1.0.0

Checks run on 25 December 2026 on one computer: Windows 10, 8 cores (16
threads); MATLAB R2026a (Update 5); Python 3.12.10 with NumPy 2.4.6 and SciPy
1.18.0. The entropy values came from the msentropy toolbox, release 2.0.0 (in
Python with Numba 0.65.1).

## Result

| Check | Outcome |
|---|---|
| Release 1.0.0 (MATLAB) against the laboratory's earlier scripts | Identical bit for bit: the cleaned series of 92 recordings (5,065,926 intervals) and 1,196 indices computed from them |
| `hrv_dfa` against the third-party code that the earlier scripts called | 276 exponents, largest relative difference 2.1 × 10⁻¹⁴ |
| MATLAB against Python | Cleaned series and entropy values identical; every other index within 8 × 10⁻¹⁴ |
| Against independent code | Time domain within 2 × 10⁻¹⁶ of mhrv; band powers within 3 × 10⁻¹³ of SciPy |
| Against known answers | A series worked out by hand, rhythms of known power, white noise and a random walk |
| Self-tests | 8 groups in MATLAB and 14 tests in Python pass, also from the unpacked release archive |
| Python package | Builds, installs into a fresh environment and passes its tests there |

Throughout, the relative difference between a value *a* and its reference *b*
is |*a* − *b*| / max(1, |*b*|).

## 1. Same numbers as the earlier scripts

The earlier scripts (`rroutlier.m`, `meanhr.m`, `sdrr.m`, `rmssd.m`, `sdsd.m`,
`pnnx.m`, `sd1.m`, `sd2.m` and `hrv_psd.m`, as kept in the laboratory's working
folder) and release 1.0.0 were run in the same MATLAB session on the same
input. Every value was required to be equal bit for bit.

| Data | Series | Values compared | Identical |
|---|---|---|---|
| Synthetic test signals in `testdata/` | 4 | cleaned series (7,560 intervals); fraction kept, 9 time-domain and Poincaré indices and 5 spectral values of each (60) | all |
| Recorded RR intervals, whole recordings of 4,826 to 146,769 beats | 92 | cleaned series (5,065,926 intervals) and fraction kept (92) | all |
| | | mean heart rate, SDNN, RMSSD, SDSD, pNN20, pNN50, SD1, SD2 (736) | all |
| | | TP, VLF, LF, HF, LF/HF of the whole recording (460) | all |

The recordings are RR-interval series held by the laboratory, in whole
milliseconds, labelled young (20), elderly (20), congestive heart failure (43)
and atrial fibrillation (9).

The earlier `hrv_psd` called `pwelch` of the Signal Processing Toolbox. The
last row therefore also shows that the spectrum computed here, without that
toolbox, equals the output of `pwelch`.

`sdann`, `hrv_dfa` and `hrv_summary` are new. The synthetic signals and their
expected values are distributed in `testdata/` and are checked by the
self-tests of both languages.

**Unusual input.** Release 1.0.0 differs from the earlier scripts in the cases
listed in section 9 of [METHODS.md](METHODS.md). The earlier behaviour was
confirmed by running the earlier scripts: `pnnx` returned 0 for a series with a
missing interval; `hrv_psd` returned an LF/HF of 4.9 for a series of equal
intervals, stopped with an error for a single interval and for an interval that
is NaN or zero, and returned numbers for a series with a negative interval;
`rroutlier` stopped with an error when no interval was plausible; and with
1,200 points per segment `pwelch` gives the frequency at 0.15 Hz a value
2.8 × 10⁻¹⁷ above 0.15, which places it in the HF band.

In the 92 whole-recording spectra a frequency fell exactly on a band limit 19
times. Rounding had placed every one of them in the band below, so the rule of
release 1.0.0 changed none of the 460 values.

## 2. Detrended fluctuation analysis

The earlier scripts computed the scaling exponents with third-party code, which
is not distributed here. `hrv_dfa` was written for this release and compared
with that code on the first 5,000 cleaned beats of each of the 92 recordings.
The three exponents (α, α1, α2; 276 values) agreed to a relative difference of
2.1 × 10⁻¹⁴ or less. On the four synthetic signals the largest difference was
2.9 × 10⁻¹⁵.

In the self-tests the fluctuation *F*(*n*) is also compared with a
straight-line fit of every box, one box at a time.

## 3. MATLAB and Python agree

Release 1.0.0 was run in MATLAB and in Python on the 92 recordings. Rows 2 to
10 are the 27 fields of `hrv_summary` for the whole recording; the last three
rows are further settings of `hrv_psd` on the cleaned series.

| Quantity | Values | Identical | Largest relative difference |
|---|---|---|---|
| Cleaned series | 5,065,926 | all | 0 |
| Fraction of intervals kept | 92 | all | 0 |
| Number of intervals and duration | 184 | 176 | 1.4 × 10⁻¹⁶ |
| Mean heart rate, mean interval, SDNN, SDANN, RMSSD, SDSD | 552 | 236 | 7.9 × 10⁻¹⁴ |
| pNN20, pNN50 | 184 | all | 0 |
| SD1, SD2, SD1/SD2 | 276 | 30 | 2.8 × 10⁻¹⁴ |
| TP, VLF, LF, HF, LF/HF | 460 | 48 | 3.7 × 10⁻¹⁴ |
| LF and HF in normalised units | 184 | 38 | 2.9 × 10⁻¹⁵ |
| α, α1, α2 | 276 | 20 | 6.7 × 10⁻¹⁴ |
| Sample entropy and the two multiscale means | 276 | all | 0 |
| TP, VLF, LF, HF, LF/HF from 5-minute segments | 460 | 120 | 4.0 × 10⁻¹⁵ |
| The same with spline interpolation | 460 | 126 | 5.5 × 10⁻¹⁵ |
| Whole recording with spline interpolation | 460 | 41 | 6.2 × 10⁻¹⁴ |

Differences of this size come from the order in which the two languages add
numbers. No value was NaN or infinite in either language. The entropy values
were computed by the msentropy toolbox from the cleaned series.

## 4. Independent implementations

**Time domain.** The function `hrv_time` of the mhrv toolbox (PhysioZoo), a
copy of which is kept with the laboratory's scripts, was run on the 92 cleaned
recordings; the function that supplies its default settings was replaced by a
stub returning the pNN threshold of 50 ms. Mean interval, SDNN, RMSSD and pNN50
differed from this release by at most 2.0 × 10⁻¹⁶.

**Frequency domain.** SciPy's `periodogram` and `welch` were given the same
4 Hz series, built separately with `numpy.interp`, with linear detrending and
the same window.

| Data | Compared | Largest relative difference |
|---|---|---|
| Four synthetic signals, whole series | TP, VLF, LF, HF | 6.2 × 10⁻¹⁵ |
| Two synthetic signals, 5-minute segments | spectrum, frequency by frequency | 3.8 × 10⁻¹² |
| 92 recordings, 5-minute segments | TP, VLF, LF, HF | 2.9 × 10⁻¹³ |

This comparison is part of the Python self-tests and is skipped when SciPy is
not installed.

## 5. Known answers

The self-tests of both languages check, among others:

- **A series of four intervals worked out by hand** for every time-domain and
  Poincaré index, and blocks of known mean for `sdann`.
- **Rhythms of known power.** An interval series that oscillates at 0.10 Hz
  with an amplitude of 30 ms has a power of 450 ms². `hrv_psd` returned
  431.4 ms² in the LF band with linear interpolation, the loss that the method
  predicts (section 5 of [METHODS.md](METHODS.md)), and 449.9 ms² with the
  spline. Less than 0.1 ms² appeared in the VLF and HF bands. A rhythm at
  0.25 Hz with an amplitude of 20 ms (200 ms²) gave 153.4 ms² in the HF band
  with linear interpolation and 198.0 ms² with the spline.
- **Band limits.** With 5-minute segments the frequencies at exactly 0.04, 0.15
  and 0.40 Hz are counted in the band below.
- **Scaling exponents.** 4,000 uncorrelated values gave α = 0.53 (0.5
  expected) and their running sum α = 1.51 (1.5 expected).
- **Cleaning.** A doubled interval, intervals outside the plausible range, a
  missing value and implausible first and last intervals in a constant series
  are all replaced by the constant. A recording that starts or ends with 60
  implausible intervals keeps NaN there, and `hrv_summary` analyses the rest.
- **Invalid arguments** are rejected with an error: 17 calls in MATLAB, 15 in
  Python.

## 6. Interpolation and HF power on recorded data

Section 5 of [METHODS.md](METHODS.md) gives the loss of power caused by linear
interpolation for simulated rhythms. On the recorded data, with 5-minute
segments, the spline gave the following power relative to linear
interpolation (median and range of the ratio within each group):

| Group (as labelled) | n | Mean interval | LF, spline / linear | HF, spline / linear |
|---|---|---|---|---|
| Young | 20 | 982 ms | 1.06 (1.03-1.09) | 1.44 (1.29-1.79) |
| Elderly | 20 | 1061 ms | 1.05 (1.02-1.11) | 1.53 (1.34-1.69) |
| Congestive heart failure | 43 | 690 ms | 1.03 (1.02-1.07) | 1.30 (1.11-1.61) |
| Atrial fibrillation | 9 | 540 ms | 1.02 (1.01-1.03) | 1.16 (1.10-1.23) |

The spline gave more HF power in every recording: 44% more in the young group
and 53% more in the elderly group (medians), whose mean intervals are near
1000 ms. For that interval the simulation predicts that linear interpolation
loses 34% of the power of a rhythm at 0.25 Hz, which corresponds to a ratio of
1.5. LF power was 2% to 6% higher with the spline (group medians).

Two cautions. Part of the additional HF power may be overshoot of the spline
next to abrupt changes that remain after cleaning; this was not separated from
the power that linear interpolation loses. And in atrial fibrillation the
intervals change irregularly from beat to beat, so neither method describes
the series well.

With 5-minute segments the frequency at exactly 0.15 Hz carried 1.2% of LF
power in these recordings (median; range 0.2% to 3.6%), an amount equal to 1.9%
of HF power (range 0.7% to 5.4%). This is what moves from LF to HF when that
frequency is assigned by rounding instead of by rule (section 1).

## 7. Cleaning of the recorded data

Fraction of intervals kept by `rroutlier` with the default settings:

| Group (as labelled) | n | Lowest | Median | Highest | Recordings below 0.95 |
|---|---|---|---|---|---|
| Young | 20 | 0.824 | 0.969 | 1.000 | 2 |
| Elderly | 20 | 0.898 | 0.999 | 1.000 | 1 |
| Congestive heart failure | 43 | 0.849 | 0.990 | 0.999 | 4 |
| Atrial fibrillation | 9 | 0.514 | 0.615 | 0.876 | 9 |

Sixteen of the 92 recordings, among them all nine with atrial fibrillation, had
fewer than 95% of their intervals kept. In atrial fibrillation successive
intervals often differ by more than 20%, so the rule replaces a large share of
the beats; it is not suited to this rhythm. The young group lost more intervals
than the elderly group (median 3.1% against 0.1%). Whether these were artefacts
or normal beats of a very variable rhythm was not examined; the second would
lower the indices of the subjects with the highest variability. No cleaned
series contained NaN.

## 8. Plausibility on recorded data

Group means of selected indices after cleaning. LF, HF and LF/HF are from
5-minute segments with linear interpolation; the other indices are from the
whole recording.

| Index | Young (n = 20) | Elderly (n = 20) | Congestive heart failure (n = 43) |
|---|---|---|---|
| Length of recording, hours (median) | 2.0 | 1.9 | 20.4 |
| Mean heart rate, beats per minute | 62.7 | 58.0 | 89.8 |
| SDNN, ms | 83.5 | 52.6 | 68.4 |
| SDANN, ms | 36.1 | 27.6 | 61.3 |
| RMSSD, ms | 55.4 | 27.8 | 21.3 |
| pNN50, % | 30.5 | 6.8 | 3.7 |
| SD1, ms | 39.2 | 19.6 | 15.1 |
| SD2, ms | 110.9 | 71.5 | 95.3 |
| LF, ms² | 1427 | 455 | 153 |
| HF, ms² | 752 | 154 | 87 |
| LF/HF | 2.56 | 4.18 | 1.56 |
| α1 | 1.10 | 1.22 | 0.87 |
| α2 | 0.98 | 1.12 | 1.14 |
| Sample entropy | 1.73 | 1.60 | 0.84 |

The elderly group had lower SDNN, RMSSD, pNN50, LF and HF than the young
group. The heart-failure group had the highest heart rate and the lowest RMSSD,
pNN50, LF, HF and sample entropy. Its short-term exponent α1 was lower than in
the other two groups, and it was the only group in which α2 exceeded α1; a
change of the short- and long-range exponents in heart failure was described by
Peng et al. (1995).

SDNN and SDANN grow with the length of a recording, so on these two indices the
heart-failure recordings (about 20 hours) cannot be compared with the others
(about 2 hours). The atrial-fibrillation recordings are left out because the
cleaning rule does not suit them (section 7).

These numbers show that the toolbox returns values of the expected size. They
are not a replication of any study: the recordings differ in length and in the
time of day they cover, and no statistical test was applied.

## 9. Speed

Seconds on the test computer for the 92 recordings (5.07 million intervals).
MATLAB may use several cores for these operations; the Python code uses one.

| Step | Earlier scripts | 1.0.0, MATLAB | 1.0.0, Python |
|---|---|---|---|
| Cleaning, eight time-domain and Poincaré indices, spectrum of the whole recording | 5.9 | 1.7 | 9.8 |
| Detrended fluctuation analysis, first 5,000 beats of each recording | 36.8 (third-party code) | 0.1 | not measured |
| Detrended fluctuation analysis, whole recordings | not run | 0.7 | 1.2 |
| Spectrum from 5-minute segments | – | 1.0 | 2.3 |
| Spectrum from 5-minute segments, spline | – | 1.1 | 2.2 |
| `hrv_summary` with 5-minute segments, without entropy | – | 2.1 | 8.4 |
| `hrv_summary` with entropy | – | 267 to 305 | about 390 |

Entropy takes nearly all of the time of `hrv_summary` on long recordings; most
of it goes to the 43 recordings of about 20 hours. The MATLAB figure in the
last row is the range of three runs, two of which shared the computer with
other work. The Python figure is processor time summed over eight processes
that ran side by side (50 s from start to finish).

## 10. Examples and packaging

- `demo_hrv` and `batch_rr_files` were run in both languages. The tables that
  `batch_rr_files` wrote for the four synthetic signals (108 values) agreed
  between MATLAB and Python to 1.8 × 10⁻¹⁴. `demo_hrv` draws its random numbers
  from the generator of each language, so its two versions print different
  numbers of the same size.
- The release archive was unpacked into an empty folder and the self-tests of
  both languages were run from there.
- The Python package was built as a wheel and installed into a fresh virtual
  environment, which used the NumPy and SciPy of the test computer; the tests
  passed against the installed package.

## 11. Not tested

- MATLAB releases other than R2026a. The code uses no feature newer than
  R2016b, but older releases were not run. Octave was not tried.
- Python versions other than 3.12, and operating systems other than Windows.
- Agreement with Kubios, the PhysioNet HRV toolkit or the spectral and
  nonlinear functions of mhrv.
- Recordings that contain long pauses in the recording itself. The functions
  treat the series as continuous: time is the running sum of the intervals.
- Detection of R waves. The toolbox starts from RR intervals.
