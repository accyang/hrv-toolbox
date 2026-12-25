# Changelog

## 1.0.0 — 2026-12-25

First release. It replaces the laboratory's working scripts for heart rate
variability, which had not been published and carried no version, licence or
citation.

### Same numbers as the earlier scripts

- `rroutlier`, `meanhr`, `sdrr`, `rmssd`, `sdsd`, `pnnx`, `sd1`, `sd2` and
  `hrv_psd` keep their names and arguments and return the same values as
  before. This was checked bit for bit on synthetic series and on 92 recorded
  series; see [docs/VALIDATION.md](docs/VALIDATION.md).

### Added

- A Python package, `hrvtoolbox`, with the same functions and the same results
  as the MATLAB code.
- `sdann`: standard deviation of the 5-minute averages.
- `hrv_dfa`: detrended fluctuation analysis, written for this release.
- `hrv_summary`: all indices of one recording in a single structure.
- Options: the limits, window and threshold of `rroutlier`; segment averaging,
  resampling rate and spline interpolation in `hrv_psd`; box sizes in
  `hrv_dfa`.
- Self-tests for both languages with shared reference values, examples, and
  the documents in `docs/`.
- Licence, citation file and this changelog.

### Changed

- `hrv_psd` no longer needs the Signal Processing Toolbox.
- `hrv_psd` counts a frequency that falls exactly on a band limit in the band
  below it, always. In the earlier script rounding could place it in the band
  above. In a spectrum of a whole recording this concerns a few frequencies out
  of thousands at most, and it changed no value in the 92 recordings used for
  validation.

The remaining changes concern unusual input and do not alter the result for a
series of valid intervals.

- `hrv_psd` returns NaN when the series has a single interval or contains an
  interval that is NaN, zero or negative. The earlier script stopped with an
  error in the first three cases and returned a meaningless number in the
  last.
- `hrv_psd` returns zero power, and NaN for LF/HF, for a series in which all
  intervals are equal. The earlier script returned the ratio of two rounding
  errors.
- `pnnx` returns NaN when the series contains NaN, like the other indices. The
  earlier script returned a percentage in which the missing differences
  counted as "not above the threshold".
- `rroutlier` no longer stops with an error when fewer than two intervals can
  be kept; the intervals it cannot fill are NaN.
- Invalid arguments are reported with an error message.

### Not carried over

- `hrv_all`, which read a set of files and wrote a table and a plot for each.
  `hrv_summary` and `examples/batch_rr_files` take its place.
- The approximate-entropy, Hurst-exponent and Kolmogorov-complexity columns of
  that table, and the functions for detecting R waves in the ECG. They relied
  on third-party code that is not ours to distribute.
- Outlier removal by empirical mode decomposition (`rroutlier_eemd`), for the
  same reason.
