# Methods

What the toolbox computes and the choices built into it. Full references are in
[PUBLICATIONS.md](PUBLICATIONS.md).

## 1. Input

Every function takes a series of RR intervals in **milliseconds**, in the order
in which the beats occurred. The indices are defined for normal-to-normal (NN)
intervals: clean the series first (section 2), or pass intervals that have
already been edited.

## 2. Cleaning: `rroutlier`

Ectopic beats, missed beats and false detections distort every index. A single
doubled interval adds as much variance as many normal ones, and it adds power
at all frequencies. `rroutlier` removes such intervals in four steps:

1. Intervals shorter than 300 ms or longer than 1800 ms are marked as missing.
2. A moving median over 100 beats is computed from the remaining intervals.
3. Intervals that differ from the moving median by more than 20% are marked as
   missing. The first and the last interval are instead set to the moving
   median, so that the series can be interpolated from end to end.
4. Missing intervals are filled by linear interpolation between the
   neighbouring intervals that were kept.

The number of intervals does not change. The function also returns the fraction
of intervals that were kept. Report it, and treat a recording with a low
fraction with caution: Chang et al. (2021) excluded recordings in which more
than 5% of the intervals had been rejected.

Missing intervals before the first or after the last interval that was kept
cannot be filled and stay NaN. With the default settings this happens only when
none of the first 50 or of the last 51 intervals is plausible, as in a
recording that starts or ends with a stretch of noise. `hrv_summary` leaves
such ends out and analyses the rest; its field `n` gives the number of
intervals analysed.

The rule assumes sinus rhythm. In atrial fibrillation successive intervals
often differ by more than 20%, so many normal-looking beats are replaced: in
the nine atrial-fibrillation recordings used for validation the function
replaced 12% to 49% of the intervals (see [VALIDATION.md](VALIDATION.md)).
Change the settings, or do not clean, for rhythms like this.

A fixed limit of 20% can also be too strict where variability is very high. In
the 20 recordings of young adults used for validation the function replaced 3%
of the intervals (median; up to 18%), against 0.1% in the elderly group. It was
not examined how many of these were normal beats. Inspect recordings of this
kind, or raise `Threshold`.

## 3. Time domain

For intervals *x*(1) … *x*(*N*) and their successive differences
*d*(*i*) = *x*(*i*+1) − *x*(*i*):

| Function | Index | Definition |
|---|---|---|
| `meanhr` | mean heart rate | mean of 60000 / *x*, in beats per minute |
| `sdrr` | SDNN | standard deviation of *x* |
| `sdann` | SDANN | standard deviation of the means of *x* over consecutive 5-minute segments |
| `rmssd` | RMSSD | square root of the mean of *d*² |
| `sdsd` | SDSD | standard deviation of *d* |
| `pnnx` | pNN50, pNN20 | percentage of \|*d*\| greater than 50 ms or 20 ms |

Standard deviations use *N* − 1 in the denominator. `pnnx` counts differences
strictly greater than the threshold. Every index is NaN for a series that
contains NaN.

For `sdann`, time runs from the start of the first interval and an interval
belongs to the segment in which it ends. Only complete segments are used.

## 4. Poincaré plot

The plot of each interval against the next is summarised by its spread across
and along the line of identity (Brennan et al., 2001):

- `sd1` = standard deviation of *d* / √2, which equals SDSD / √2;
- `sd2` = standard deviation of (*x*(*i*) + *x*(*i*+1)) / √2 about its mean.

## 5. Frequency domain: `hrv_psd`

1. Each interval is placed at the time it ends, and the series is resampled at
   4 Hz by linear interpolation (a cubic spline can be chosen instead; see
   "Interpolation" below).
2. The resampled series is detrended by removing a straight line and multiplied
   by a Hann window.
3. The one-sided periodogram is computed and summed over each band:

| Output | Band |
|---|---|
| TP | above 0 up to 0.40 Hz |
| VLF | above 0.003 up to 0.04 Hz |
| LF | above 0.04 up to 0.15 Hz |
| HF | above 0.15 up to 0.40 Hz |

Power is in ms². These are the bands of the Task Force (1996) and of the
laboratory's studies. The studies took the natural logarithm of the power
before statistics; the function returns the power itself.

A frequency that falls exactly on a limit belongs to the band below it. This
matters when segments are used: with 5-minute segments the spectrum has a
frequency at exactly 0.04, 0.15 and 0.40 Hz.

A segment without variation (all intervals equal) has no power. If every
segment is like that, the four powers are 0 and LF/HF is NaN.

**Segments.** By default the whole recording is one segment. With the
`Segment`/`segment` option the resampled series is cut into consecutive
segments, the spectrum of each is computed as above, and the spectra are
averaged before the bands are summed. The laboratory's studies of 24-hour
recordings used segments of 5 minutes (Lu et al., 2016) or 30 minutes (Chen et
al., 2013). LF/HF is the ratio of the averaged powers, not the average of the
ratios of the segments. The lowest frequency a segment can resolve is one cycle
per segment, so a 5-minute segment covers the VLF band only from 0.0033 Hz.

**Normalised units.** `hrv_summary` also returns LF and HF as a percentage of
LF + HF.

**Window.** The Hann window is the form without zero end points, *w*(*k*) =
0.5 (1 − cos(2π*k* / (*n* + 1))) for *k* = 1 … *n*. This is MATLAB's
`hanning(n)`, which the earlier scripts used. The other common form, which
starts and ends at zero (MATLAB's `hann(n)`), gives band powers that differ by
up to 0.05% on the test signals.

**Interpolation.** Joining the beats by straight lines smooths the series, so
linear interpolation lowers the power of fast rhythms. The loss grows with the
frequency of the rhythm and with the length of the interval. It was measured on
simulated series that carry one rhythm of known power:

| Mean interval | Rhythm | Power lost, linear | Power lost, spline |
|---|---|---|---|
| 600 ms (100 beats per minute) | 0.10 Hz | 2.4% | 0.0% |
| | 0.25 Hz | 13.9% | 0.3% |
| | 0.35 Hz | 25.5% | 1.3% |
| 800 ms (75 beats per minute) | 0.10 Hz | 4.1% | 0.0% |
| | 0.25 Hz | 23.4% | 1.0% |
| | 0.35 Hz | 41.1% | 5.0% |
| 1000 ms (60 beats per minute) | 0.10 Hz | 6.4% | 0.1% |
| | 0.25 Hz | 34.1% | 2.9% |
| | 0.35 Hz | 57.2% | 16.0% |

The losses with linear interpolation are within 0.4 percentage points of
1 − sinc⁴(*f* *T*), where *f* is the frequency of the rhythm, *T* the mean
interval in seconds and sinc(*x*) = sin(π*x*) / (π*x*). That is the response of
a filter that joins equally spaced points by straight lines.

On recorded data the difference is of the same size: in the recordings of
healthy adults used for validation, whose mean interval is about 1000 ms, the
spline gave 44% to 53% more HF power than linear interpolation (section 6 of
[VALIDATION.md](VALIDATION.md)).

Linear interpolation is the default because the laboratory's earlier scripts
used it, so the numbers stay comparable. With the option `'Interp', 'spline'`
(MATLAB) or `interp="spline"` (Python, needs SciPy) the series is resampled
with a cubic spline through the beats, with not-a-knot end conditions. Three
cautions:

- HF power computed with one method cannot be compared with HF power computed
  with the other. LF/HF changes too.
- A spline can overshoot next to an abrupt change, such as an ectopic beat that
  was not removed. Clean the series first.
- No interpolation recovers rhythms faster than half the heart rate: with a
  mean interval of 1000 ms that limit is 0.5 Hz, and the spline already loses
  16% at 0.35 Hz.

## 6. Detrended fluctuation analysis: `hrv_dfa`

Following Peng et al. (1995):

1. The series is integrated after its mean is removed.
2. The integrated series is cut into boxes of *n* beats. A straight line is
   fitted to each box and subtracted.
3. *F*(*n*) is the root mean square of what remains.
4. A scaling exponent is the slope of log *F*(*n*) against log *n*.

Boxes do not overlap and start at the first beat; beats left over at the end
are not used. By default *n* runs from 4 to 37 beats, the short-term exponent
α1 is fitted over 4 to 11 beats and the long-term exponent α2 over 12 to 37
beats. The split at 11 beats is the one used by Ko et al. (2013). The upper
limit of 37 beats comes from the laboratory's earlier scripts; for long
recordings a wider range can be set, for example `'Scales', 4:64, 'Alpha2',
[12 64]`.

An exponent near 0.5 indicates uncorrelated intervals, near 1.0 a 1/f-like
series, and near 1.5 a random walk.

## 7. Entropy

`hrv_summary` reports sample entropy (*m* = 2, *r* = 0.15) and the mean
multiscale entropy over scales 1-5 and 6-10 when the
[msentropy toolbox](https://github.com/accyang/msentropy) is installed, and NaN
otherwise. For other settings call `msentropy` directly on the cleaned series.

## 8. Agreement between MATLAB and Python

Both implementations perform the same operations in the same order, including
the moving median, the interpolation and the placement of the resampling
points. Results agree to within the rounding of floating-point arithmetic. On
92 recordings the cleaned series were identical and no index differed by more
than 8 × 10⁻¹⁴ in relative terms; the figures for each index are in
[VALIDATION.md](VALIDATION.md).

## 9. Relation to the laboratory's earlier scripts

`rroutlier`, `meanhr`, `sdrr`, `rmssd`, `sdsd`, `pnnx`, `sd1`, `sd2` and
`hrv_psd` keep their names and arguments and return the same values as before.
`hrv_psd` no longer needs the Signal Processing Toolbox.

The behaviour differs in the following cases only:

- **A frequency exactly on a band limit.** It is always counted in the band
  below the limit. In the earlier `hrv_psd` rounding could place it in the band
  above. The earlier script analysed a whole recording as one segment, which
  gives thousands of frequencies of which a few at most lie on a limit, so its
  results are not affected in practice: none of the 460 spectral values of the
  validation recordings changed (see [VALIDATION.md](VALIDATION.md)).
- **A series with a single interval, or with an interval that is NaN, zero or
  negative.** `hrv_psd` returns NaN. The earlier script stopped with an error
  in the first three cases and returned a meaningless number in the last.
- **A series in which all intervals are equal.** `hrv_psd` returns zero power
  and NaN for LF/HF, where the earlier script returned the ratio of two
  rounding errors.
- **A series that contains NaN.** `pnnx` returns NaN, like the other indices.
  The earlier script returned a percentage.
- **Fewer than two intervals kept by `rroutlier`.** The intervals that cannot
  be filled are NaN, where the earlier script stopped with an error.

The following parts of the earlier scripts are **not** carried over:

- `hrv_all`, which read a set of files and wrote a table. Use `hrv_summary` in
  a loop; `examples/batch_rr_files` shows how.
- The approximate-entropy, Hurst-exponent and Kolmogorov-complexity columns of
  that table. They were computed by third-party functions that are not ours to
  distribute.
- The detrended fluctuation analysis was also third-party code. `hrv_dfa` is a
  new implementation that gives the same exponents.

## 10. Not included

- Detection of R waves in the ECG. The toolbox starts from RR intervals.
- Lomb-Scargle and autoregressive spectra, the triangular index, the SDNN
  index, heart rate fragmentation and other indices not listed above.
- Cardiopulmonary coupling and the information-based similarity index.
