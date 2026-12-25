"""Heart rate variability (HRV) indices from RR-interval series.

RR intervals are given in milliseconds throughout.  The functions give the
same numbers as the MATLAB functions of the same names in this toolbox.

HRV toolbox 1.0.0 (2026-12-25)
Laboratory of Precision Psychiatry, https://precisionpsychiatry.org/
Licence: see the LICENSE file.  How to cite: see README.md.
"""

from __future__ import annotations

import math

import numpy as np

from ._version import __version__

__all__ = [
    "rroutlier",
    "meanhr",
    "sdrr",
    "sdann",
    "rmssd",
    "sdsd",
    "pnnx",
    "sd1",
    "sd2",
    "hrv_psd",
    "hrv_dfa",
    "hrv_summary",
]

_NAN = float("nan")


# --------------------------------------------------------------------------
# Helpers
# --------------------------------------------------------------------------
def _as_rr(rr):
    """Return the RR series as a new 1-D float64 array."""
    a = np.asarray(rr)
    if a.dtype.kind not in "fiub":
        raise TypeError("rr must be a real numeric sequence of intervals in milliseconds")
    if a.ndim == 0 or (a.ndim == 2 and 1 in a.shape):
        a = a.ravel()                                  # one number is a series of one interval
    if a.ndim != 1 or a.size == 0:
        raise ValueError("rr must be a non-empty one-dimensional sequence")
    return a.astype(np.float64)


def _std(x):
    """Standard deviation with divisor n - 1; nan for fewer than one value."""
    if x.size == 0:
        return _NAN
    if x.size == 1:
        return 0.0
    return float(np.std(x, ddof=1))


def _movmedian(y, k):
    """Moving median over k points that ignores nan, as MATLAB movmedian.

    For an even k the window holds the k/2 points before the current one,
    the current one and the k/2 - 1 points after it.  Windows are shortened
    at the two ends.  A window with no valid point gives nan.
    """
    n = y.shape[0]
    if k % 2 == 0:
        before, after = k // 2, k // 2 - 1
    else:
        before = after = (k - 1) // 2
    padded = np.concatenate([np.full(before, np.nan), y, np.full(after, np.nan)])
    out = np.empty(n)
    chunk = max(1, 2_000_000 // k)
    for start in range(0, n, chunk):
        stop = min(start + chunk, n)
        windows = np.lib.stride_tricks.sliding_window_view(padded[start:stop + k - 1], k)
        ordered = np.sort(windows, axis=1)             # nan is sorted last
        count = k - np.isnan(ordered).sum(axis=1)
        rows = np.arange(stop - start)
        lo = ordered[rows, np.maximum((count - 1) // 2, 0)]
        hi = ordered[rows, np.maximum(count // 2, 0)]
        with np.errstate(invalid="ignore"):
            median = (lo + hi) / 2
        median[count == 0] = np.nan
        out[start:stop] = median
    return out


def _interp_linear(xp, fp, x):
    """Linear interpolation as MATLAB interp1: nan outside the range of xp."""
    out = np.full(x.shape, np.nan)
    inside = (x >= xp[0]) & (x <= xp[-1])
    xi = x[inside]
    j = np.searchsorted(xp, xi, side="right") - 1
    j = np.clip(j, 0, xp.shape[0] - 2)
    x0, x1 = xp[j], xp[j + 1]
    y0, y1 = fp[j], fp[j + 1]
    # Weighted form, which is the one MATLAB's interp1 evaluates.  Between two
    # equal values the result is that value exactly, as in MATLAB.
    w = (xi - x0) / (x1 - x0)
    out[inside] = np.where(y0 == y1, y0, y0 * (1 - w) + y1 * w)
    return out


def _colon(a, d, b):
    """The values of MATLAB's a:d:b for d > 0 (same rounding rules)."""
    if not (b >= a):
        return np.empty(0)
    tol = 2.0 * np.finfo(float).eps * max(abs(a), abs(b))
    n = int(round((b - a) / d))
    if (a + n * d) - b > tol:
        n -= 1
    c = a + n * d
    if c - b > -tol:
        c = b
    out = np.empty(n + 1)
    k = np.arange(0, n // 2 + 1)
    out[k] = a + k * d
    out[n - k] = c - k * d
    if n % 2 == 0:
        out[n // 2] = (a + c) / 2
    return out


def _hann(n):
    """Symmetric Hann window of n points without the zero end points."""
    half = n // 2 if n % 2 == 0 else (n + 1) // 2
    w = 0.5 * (1 - np.cos(2 * np.pi * np.arange(1, half + 1) / (n + 1)))
    if n % 2 == 0:
        return np.concatenate([w, w[::-1]])
    return np.concatenate([w, w[-2::-1]])


def _detrend(x):
    """Remove the least-squares straight line from x."""
    n = x.shape[0]
    design = np.column_stack([np.arange(1, n + 1) / n, np.ones(n)])
    coef, *_ = np.linalg.lstsq(design, x, rcond=None)
    return x - design @ coef


# --------------------------------------------------------------------------
# Cleaning
# --------------------------------------------------------------------------
def rroutlier(rr, *, min_rr=300, max_rr=1800, window=100, threshold=0.2,
              return_replaced=False):
    """Remove outliers and ectopic beats from an RR-interval series.

    1. Intervals shorter than ``min_rr`` or longer than ``max_rr`` are marked
       as missing.
    2. A moving median over ``window`` beats is computed, ignoring the missing
       intervals.
    3. Intervals that differ from the moving median by more than ``threshold``
       (as a fraction) are marked as missing.  The first and the last interval
       are instead set to the moving median, so that the series can be
       interpolated from end to end.
    4. Missing intervals are filled by linear interpolation between the
       neighbouring intervals that were kept.

    Missing intervals before the first or after the last interval that was
    kept cannot be filled and stay ``nan``.  With the default settings this
    happens only when none of the first 50 or of the last 51 intervals is
    plausible, for example when a recording starts with a stretch of noise.
    :func:`hrv_summary` leaves such ends out; to do the same by hand, use
    ``rrf[~np.isnan(rrf)]``.

    Parameters
    ----------
    rr : array_like
        RR intervals in milliseconds.  ``nan`` is treated as a missing
        interval.
    min_rr, max_rr : float, default 300 and 1800
        Shortest and longest plausible interval in milliseconds.
    window : int, default 100
        Length of the moving median in beats.
    threshold : float, default 0.2
        Largest relative difference from the moving median.
    return_replaced : bool, default False
        Also return a boolean array that is true where the cleaned series
        differs from ``rr``.

    Returns
    -------
    rrf : ndarray
        The cleaned series, as long as ``rr``.
    valid : float
        Fraction of intervals that were kept (0 to 1).  The first and the last
        interval count as kept.
    replaced : ndarray of bool
        Only when ``return_replaced`` is true.

    Examples
    --------
    >>> import numpy as np
    >>> from hrvtoolbox import rroutlier
    >>> rr = np.loadtxt("subject01.txt")          # RR intervals in ms
    >>> rrf, valid = rroutlier(rr)
    """
    if isinstance(window, bool) or not isinstance(window, (int, np.integer)) or window < 1:
        raise ValueError("window must be a positive whole number of beats")
    rr = _as_rr(rr)
    n = rr.shape[0]
    y = rr.copy()

    with np.errstate(invalid="ignore", divide="ignore"):
        # 1. implausible intervals
        y[y < min_rr] = np.nan
        y[y > max_rr] = np.nan

        # 2. moving median of the plausible intervals
        m = _movmedian(y, int(window))

        # 3. the two ends are set to the moving median, interior beats dropped
        if np.isnan(y[0]):
            y[0] = m[0]
        if np.isnan(y[-1]):
            y[-1] = m[-1]
        if abs((y[0] - m[0]) / m[0]) > threshold:
            y[0] = m[0]
        if abs((y[-1] - m[-1]) / m[-1]) > threshold:
            y[-1] = m[-1]
        if n > 2:
            inner = y[1:-1]
            inner[np.abs((inner - m[1:-1]) / m[1:-1]) > threshold] = np.nan

    # 4. fill the gaps; what lies outside the kept intervals stays missing
    gap = np.isnan(y)
    valid = float((n - gap.sum()) / n)
    rrf = y
    if (~gap).sum() >= 2:
        index = np.arange(1.0, n + 1)
        rrf = _interp_linear(index[~gap], y[~gap], index)
    if return_replaced:
        return rrf, valid, ~(rrf == rr)
    return rrf, valid


# --------------------------------------------------------------------------
# Time domain and Poincare plot
# --------------------------------------------------------------------------
def meanhr(rr):
    """Mean heart rate in beats per minute.

    Each RR interval (in milliseconds) is converted to a rate, 60000 / rr,
    and the rates are averaged.
    """
    rr = _as_rr(rr)
    with np.errstate(divide="ignore", invalid="ignore"):
        return float(np.mean(60000.0 / rr))


def sdrr(rr):
    """Standard deviation of the RR intervals (SDNN), divisor n - 1."""
    return _std(_as_rr(rr))


def sdann(rr, seglen=300):
    """Standard deviation of the 5-minute averages of the RR intervals.

    The recording is divided into consecutive segments of ``seglen`` seconds
    (default 300).  The RR intervals of each segment are averaged and the
    standard deviation of the averages is returned, in milliseconds.

    Time runs from the start of the first interval; an interval belongs to
    the segment in which it ends.  Only complete segments are used.  The
    result is ``nan`` for fewer than two complete segments.
    """
    if isinstance(seglen, bool) or not isinstance(seglen, (int, float, np.integer, np.floating)) \
            or not math.isfinite(seglen) or seglen <= 0:
        raise ValueError("seglen must be a positive number of seconds")
    rr = _as_rr(rr)
    t = np.cumsum(rr / 1000)
    if not math.isfinite(t[-1]):
        return _NAN
    nseg = int(math.floor(t[-1] / seglen))
    if nseg < 2:
        return _NAN
    seg = np.ceil(t / seglen).astype(np.int64)
    keep = (seg >= 1) & (seg <= nseg)
    total = np.bincount(seg[keep] - 1, weights=rr[keep], minlength=nseg)
    count = np.bincount(seg[keep] - 1, minlength=nseg)
    means = total[count > 0] / count[count > 0]
    if means.size < 2:
        return _NAN
    return _std(means)


def rmssd(rr):
    """Root mean square of successive differences of the RR intervals."""
    rr = _as_rr(rr)
    if rr.size < 2:
        return _NAN
    return float(np.sqrt(np.mean(np.diff(rr) ** 2)))


def sdsd(rr):
    """Standard deviation of successive differences, divisor n - 1."""
    return _std(np.diff(_as_rr(rr)))


def pnnx(rr, x=50):
    """Percentage of successive RR intervals that differ by more than x ms.

    ``pnnx(rr, 50)`` is pNN50 and ``pnnx(rr, 20)`` is pNN20.  The result is
    ``nan`` if ``rr`` contains ``nan``.
    """
    if isinstance(x, bool) or not isinstance(x, (int, float, np.integer, np.floating)) or not x >= 0:
        raise ValueError("x must be a number of milliseconds, 0 or larger")
    rr = _as_rr(rr)
    d = np.abs(np.diff(rr))
    if d.size == 0 or np.isnan(d).any():               # undefined, as for the other indices
        return _NAN
    return float(np.count_nonzero(d > x) / d.size * 100)


def sd1(rr):
    """Short-axis standard deviation of the Poincare plot.

    ``std(diff(rr) / sqrt(2))``: the spread of the points (each interval
    against the next) across the line of identity.  Equals SDSD / sqrt(2).
    """
    return _std(np.diff(_as_rr(rr)) / math.sqrt(2))


def sd2(rr):
    """Long-axis standard deviation of the Poincare plot.

    The spread of the points (each interval against the next) along the line
    of identity:
    ``std((rr[i] + rr[i+1] - mean(rr[:-1]) - mean(rr[1:])) / sqrt(2))``.
    """
    rr = _as_rr(rr)
    if rr.size < 2:
        return _NAN
    meanx = np.mean(rr[:-1])
    meany = np.mean(rr[1:])
    return _std((rr[:-1] + rr[1:] - meanx - meany) / math.sqrt(2))


# --------------------------------------------------------------------------
# Frequency domain
# --------------------------------------------------------------------------
def hrv_psd(rr, *, fs=4, segment=None, interp="linear", return_spectrum=False):
    """Frequency-domain heart rate variability from RR intervals.

    The power spectrum of the RR series (in milliseconds) is estimated and
    summed over the standard bands, in ms^2:

    ====== ===================================================
    TP     total power, all frequencies above zero up to 0.40 Hz
    VLF    very low frequency, above 0.003 up to 0.04 Hz
    LF     low frequency, above 0.04 up to 0.15 Hz
    HF     high frequency, above 0.15 up to 0.40 Hz
    LF_HF  LF divided by HF
    ====== ===================================================

    A frequency that falls exactly on a limit belongs to the band below it.

    1. The intervals are placed on a time axis (each at the time it ends)
       and resampled at ``fs`` hertz by linear interpolation.
    2. The resampled series is detrended by removing a straight line and
       multiplied by a Hann window.
    3. The one-sided periodogram is computed and summed over each band.

    Clean the series first (see :func:`rroutlier`): ectopic beats and
    artefacts add power at all frequencies.

    Parameters
    ----------
    rr : array_like
        RR intervals in milliseconds.
    fs : float, default 4
        Resampling rate in hertz.
    segment : float, optional
        Segment length in seconds, for example 300.  The resampled series is
        cut into consecutive segments of this length, the spectrum of each is
        computed and the spectra are averaged before the bands are summed.  A
        last, incomplete segment is left out.  By default the whole recording
        is one segment.
    interp : {"linear", "spline"}, default "linear"
        How the series is resampled.  Straight lines smooth the series and so
        lower the power of fast rhythms, HF most of all; a cubic spline does
        this far less (see docs/METHODS.md).  ``"linear"`` is the method of
        the laboratory's earlier scripts.  ``"spline"`` needs SciPy.
    return_spectrum : bool, default False
        Also return the frequencies (Hz) and the spectrum (ms^2/Hz).

    Returns
    -------
    TP, VLF, LF, HF, LF_HF : float
        ``nan`` when fewer than two intervals are given (four with a spline),
        when an interval is nan, zero or negative, or when no complete segment
        is available.  A segment without variation (all intervals equal) has
        no power; if every segment is like that, the four powers are 0 and
        ``LF_HF`` is ``nan``.
    f, pxx : ndarray
        Only when ``return_spectrum`` is true.

    Examples
    --------
    >>> from hrvtoolbox import rroutlier, hrv_psd
    >>> rrf, _ = rroutlier(rr)
    >>> tp, vlf, lf, hf, ratio = hrv_psd(rrf, segment=300)
    """
    if isinstance(fs, bool) or not isinstance(fs, (int, float, np.integer, np.floating)) \
            or not math.isfinite(fs) or fs <= 0:
        raise ValueError("fs must be a positive number of hertz")
    if segment is not None and (isinstance(segment, bool)
                                or not isinstance(segment, (int, float, np.integer, np.floating))
                                or not math.isfinite(segment) or segment <= 0):
        raise ValueError("segment must be a positive number of seconds, or None")
    if interp not in ("linear", "spline"):
        raise ValueError("interp must be 'linear' or 'spline'")
    rr = _as_rr(rr)

    empty = (_NAN, _NAN, _NAN, _NAN, _NAN)
    no_spectrum = (np.empty(0), np.empty(0))
    if (rr.shape[0] < 2 or not np.all(np.isfinite(rr)) or np.any(rr <= 0)
            or (interp == "spline" and rr.shape[0] < 4)):
        return empty + no_spectrum if return_spectrum else empty

    # 1. evenly sampled tachogram
    t = np.cumsum(rr / 1000)
    tt = _colon(t[0], 1 / fs, t[-1])
    if interp == "linear":
        yy = _interp_linear(t, rr, tt)
    else:
        try:
            from scipy.interpolate import CubicSpline
        except ImportError:
            raise ImportError("interp='spline' needs SciPy: pip install scipy") from None
        yy = CubicSpline(t, rr, bc_type="not-a-knot")(tt)

    # 2-3. spectrum of each segment
    if segment is None:
        n, nseg = yy.shape[0], 1
    else:
        n = int(round(segment * fs))
        nseg = yy.shape[0] // n if n > 0 else 0
    if n < 2 or nseg < 1:
        return empty + no_spectrum if return_spectrum else empty
    w = _hann(n)
    u = float(w @ w)
    nf = n // 2 + 1
    acc = np.zeros(nf)
    for s in range(nseg):
        seg = yy[s * n:(s + 1) * n]
        x = _detrend(seg)
        if np.max(np.abs(x)) <= 1e-10 * np.max(np.abs(seg)):
            continue                                   # no variation: only rounding error is left
        spectrum = np.abs(np.fft.rfft(x * w, n)) ** 2 / u
        # one-sided: every bin except zero frequency and Nyquist is doubled
        if n % 2 == 0:
            spectrum[1:nf - 1] *= 2
        else:
            spectrum[1:] *= 2
        acc += spectrum / fs
    pxx = acc / nseg
    # Multiply before dividing: a frequency that falls exactly on a band limit
    # (0.15 Hz with 5-minute segments, for example) is then exactly that number
    # and belongs to the lower band, as stated above.
    f = np.arange(nf) * fs / n

    # band power: sum of the spectrum times the frequency step
    df = fs / n
    itp = np.flatnonzero(f <= 0.4)[1:]                 # leave out zero frequency
    ivlf = (f > 0.003) & (f <= 0.04)
    ilf = (f > 0.04) & (f <= 0.15)
    ihf = (f > 0.15) & (f <= 0.4)
    tp = float(pxx[itp].sum() * df)
    vlf = float(pxx[ivlf].sum() * df)
    lf = float(pxx[ilf].sum() * df)
    hf = float(pxx[ihf].sum() * df)
    with np.errstate(divide="ignore", invalid="ignore"):
        lf_hf = float(np.float64(pxx[ilf].sum()) / np.float64(pxx[ihf].sum()))
    result = (tp, vlf, lf, hf, lf_hf)
    return result + (f, pxx) if return_spectrum else result


# --------------------------------------------------------------------------
# Detrended fluctuation analysis
# --------------------------------------------------------------------------
def _dfa_slope(n, f, lo, hi):
    use = (n >= lo) & (n <= hi) & np.isfinite(f) & (f > 0)
    if use.sum() < 2:
        return _NAN
    return float(np.polyfit(np.log(n[use]), np.log(f[use]), 1)[0])


def _dfa_range(r, name):
    try:
        lo, hi = (float(v) for v in r)
    except (TypeError, ValueError):
        raise ValueError(f"{name} must be (smallest, largest) box size") from None
    if not lo <= hi:
        raise ValueError(f"{name} must be (smallest, largest) box size")
    return lo, hi


def hrv_dfa(rr, *, scales=range(4, 38), alpha1=(4, 11), alpha2=(12, 37),
            return_curve=False):
    """Detrended fluctuation analysis of an RR-interval series.

    Scaling exponents of detrended fluctuation analysis (Peng et al., 1995):

    1. The series is integrated after its mean is removed.
    2. The integrated series is cut into boxes of ``n`` beats.  A straight
       line is fitted to each box and subtracted.
    3. ``F(n)`` is the root mean square of what remains.
    4. A scaling exponent is the slope of ``log F(n)`` against ``log n``.

    Boxes do not overlap and start at the first beat; beats left over at the
    end are not used.

    Parameters
    ----------
    rr : array_like
        RR intervals in milliseconds.
    scales : sequence of int, default 4 .. 37
        Box sizes in beats, whole numbers of 3 or more.
    alpha1, alpha2 : (int, int), default (4, 11) and (12, 37)
        Smallest and largest box size for the short-term and the long-term
        exponent.
    return_curve : bool, default False
        Also return the box sizes and the fluctuation ``F(n)``.

    Returns
    -------
    alpha, alpha1, alpha2 : float
        Slope over all box sizes, over the ``alpha1`` range and over the
        ``alpha2`` range.  ``nan`` when fewer than two of the box sizes fit
        into the series.
    n, F : ndarray
        Only when ``return_curve`` is true.

    Examples
    --------
    >>> from hrvtoolbox import rroutlier, hrv_dfa
    >>> a, a1, a2 = hrv_dfa(rroutlier(rr)[0])
    """
    n = np.asarray(list(scales))
    if n.ndim != 1 or n.size == 0 or n.dtype.kind not in "iuf" \
            or np.any(n != np.floor(n)) or np.any(n < 3):
        raise ValueError("scales must be whole numbers of 3 or more")
    n = n.astype(np.int64)
    r1 = _dfa_range(alpha1, "alpha1")
    r2 = _dfa_range(alpha2, "alpha2")
    x = _as_rr(rr)

    total = x.shape[0]
    f = np.full(n.shape[0], np.nan)
    if np.all(np.isfinite(x)):
        y = np.cumsum(x - x.mean())                    # integrated series
        for i, ni in enumerate(n):
            ni = int(ni)
            boxes = total // ni
            if boxes < 1:
                continue
            seg = y[:boxes * ni].reshape(boxes, ni)    # one box per row
            t = np.arange(1, ni + 1) - (ni + 1) / 2    # centred time in a box
            slope = (seg @ t) / (t @ t)
            resid = seg - slope[:, None] * t[None, :] - seg.mean(axis=1, keepdims=True)
            f[i] = math.sqrt(float(np.sum(resid ** 2)) / (boxes * ni))

    nf = n.astype(np.float64)
    result = (_dfa_slope(nf, f, -math.inf, math.inf),
              _dfa_slope(nf, f, *r1),
              _dfa_slope(nf, f, *r2))
    return result + (n, f) if return_curve else result


# --------------------------------------------------------------------------
# Summary
# --------------------------------------------------------------------------
def hrv_summary(rr, *, clean=True, segment=None, interp="linear"):
    """Standard heart rate variability indices of one RR series.

    The series (RR intervals in milliseconds) is cleaned with
    :func:`rroutlier` and the indices are computed from the cleaned series.

    Intervals at the start or the end of ``rr`` that :func:`rroutlier` could
    not fill (a recording that begins or ends with a stretch of noise) are
    left out of the analysis, so ``n`` can be smaller than the number of
    intervals in ``rr``.  Look at ``valid`` before using the indices.

    Parameters
    ----------
    rr : array_like
        RR intervals in milliseconds.
    clean : bool, default True
        With ``False`` the series is analysed as given and ``valid`` is
        ``nan``.
    segment : float, optional
        Segment length in seconds for the spectrum, for example 300; see
        :func:`hrv_psd`.  By default the whole recording is one segment.
    interp : {"linear", "spline"}, default "linear"
        How the series is resampled for the spectrum; see :func:`hrv_psd`.

    Returns
    -------
    dict
        ``n`` (intervals analysed), ``duration`` (their total length in
        seconds), ``valid`` (fraction of the intervals of ``rr`` that were
        kept);
        ``meanhr`` (beats per minute), ``meanrr``, ``sdnn``, ``sdann``,
        ``rmssd``, ``sdsd`` (ms), ``pnn20``, ``pnn50`` (%);
        ``sd1``, ``sd2`` (ms), ``sd1_sd2``;
        ``tp``, ``vlf``, ``lf``, ``hf`` (ms^2), ``lf_hf``, ``lfnu``, ``hfnu``
        (LF and HF as a percentage of LF + HF);
        ``alpha``, ``alpha1``, ``alpha2`` (detrended fluctuation analysis);
        ``sampen`` (sample entropy, m = 2, r = 0.15), ``mse_1_5`` and
        ``mse_6_10`` (mean multiscale entropy over scales 1-5 and 6-10).  The
        three entropy values need the ``msentropy`` package and are ``nan``
        without it.

    Examples
    --------
    >>> import numpy as np
    >>> from hrvtoolbox import hrv_summary
    >>> s = hrv_summary(np.loadtxt("subject01.txt"), segment=300)
    >>> round(s["sdnn"], 1)                             # doctest: +SKIP
    """
    rr = _as_rr(rr)
    if clean:
        x, valid = rroutlier(rr)
        filled = np.flatnonzero(~np.isnan(x))
        if filled.size:
            x = x[filled[0]:filled[-1] + 1]            # ends that could not be filled are left out
    else:
        x, valid = rr, _NAN

    s = {}
    s["n"] = int(x.shape[0])
    s["duration"] = float(np.sum(x) / 1000)
    s["valid"] = valid

    s["meanhr"] = meanhr(x)
    s["meanrr"] = float(np.mean(x))
    s["sdnn"] = sdrr(x)
    s["sdann"] = sdann(x)
    s["rmssd"] = rmssd(x)
    s["sdsd"] = sdsd(x)
    s["pnn20"] = pnnx(x, 20)
    s["pnn50"] = pnnx(x, 50)

    s["sd1"] = sd1(x)
    s["sd2"] = sd2(x)
    with np.errstate(divide="ignore", invalid="ignore"):
        s["sd1_sd2"] = float(np.float64(s["sd1"]) / np.float64(s["sd2"]))

    s["tp"], s["vlf"], s["lf"], s["hf"], s["lf_hf"] = hrv_psd(x, segment=segment, interp=interp)
    with np.errstate(divide="ignore", invalid="ignore"):
        both = np.float64(s["lf"]) + np.float64(s["hf"])
        s["lfnu"] = float(100 * np.float64(s["lf"]) / both)
        s["hfnu"] = float(100 * np.float64(s["hf"]) / both)

    s["alpha"], s["alpha1"], s["alpha2"] = hrv_dfa(x)

    s["sampen"] = s["mse_1_5"] = s["mse_6_10"] = _NAN
    if np.all(np.isfinite(x)):
        try:
            from msentropy import msentropy
        except ImportError:
            msentropy = None
        if msentropy is not None:
            e = np.asarray(msentropy(x, 2, 0.15, 10), dtype=np.float64)
            s["sampen"] = float(e[0])
            for key, part in (("mse_1_5", e[:5]), ("mse_6_10", e[5:10])):
                finite = part[np.isfinite(part)]
                s[key] = float(finite.mean()) if finite.size else _NAN
    return s
