"""hrvtoolbox: heart rate variability indices from RR-interval series.

RR intervals are given in milliseconds.

>>> from hrvtoolbox import hrv_summary
>>> s = hrv_summary(rr, segment=300)

Functions
---------
rroutlier      remove outliers and ectopic beats
meanhr         mean heart rate
sdrr, sdann    standard deviation of the intervals and of their 5-minute averages
rmssd, sdsd    root mean square and standard deviation of successive differences
pnnx           percentage of successive differences above x ms (pNN50, pNN20)
sd1, sd2       Poincare plot
hrv_psd        frequency-domain indices (TP, VLF, LF, HF, LF/HF)
hrv_dfa        detrended fluctuation analysis
hrv_summary    all of the above for one recording

The MATLAB functions of the same names give the same numbers.
Licence: see the LICENSE file.  How to cite: see README.md.
"""

from ._core import (
    hrv_dfa,
    hrv_psd,
    hrv_summary,
    meanhr,
    pnnx,
    rmssd,
    rroutlier,
    sd1,
    sd2,
    sdann,
    sdrr,
    sdsd,
)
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
    "__version__",
]
