"""Heart rate variability of a simulated recording, with and without artefacts.

The script simulates RR intervals around 850 ms with a rhythm at 0.10 Hz (LF
band) and one at 0.25 Hz (HF band), then adds a missed beat, a false detection
and a premature beat.  It prints the indices of the clean series, of the
series with artefacts as it is, and of the series with artefacts after
cleaning.  Four bad intervals among 2000 are enough to change most indices;
cleaning restores them.

    python demo_hrv.py

HRV toolbox 1.0.0 (2026-12-25).  Licence: see the LICENSE file.
"""

import math
import os
import sys

import numpy as np

try:
    from hrvtoolbox import hrv_summary, rroutlier
except ImportError:  # run from a source checkout without installing
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
    from hrvtoolbox import hrv_summary, rroutlier


def main():
    rng = np.random.default_rng(1)
    n = 2000
    rr = np.empty(n)
    t = 0.0
    for i in range(n):
        rr[i] = round(850 + 30 * math.sin(2 * math.pi * 0.10 * t)
                      + 20 * math.sin(2 * math.pi * 0.25 * t) + 10 * rng.standard_normal())
        t += rr[i] / 1000

    bad = rr.copy()
    bad[499] = 2 * bad[499]                 # a missed beat doubles the interval
    bad[1199] = 150                         # a false detection
    bad[1499] = round(0.6 * bad[1499])      # a premature beat ...
    bad[1500] = round(1.4 * bad[1500])      # ... and the pause that follows it

    rrf, valid = rroutlier(bad)
    print(f"{int(np.sum(rrf != bad))} of {n} intervals were replaced; {100 * valid:.2f}% were kept.\n")

    a = hrv_summary(rr)
    b = hrv_summary(bad, clean=False)
    c = hrv_summary(bad)
    print(f"{'index':8s} {'clean':>12s} {'with artefacts':>16s} {'cleaned':>12s}")
    for key in ("meanhr", "sdnn", "rmssd", "pnn50", "sd1", "sd2", "lf", "hf", "lf_hf", "alpha1"):
        print(f"{key:8s} {a[key]:12.2f} {b[key]:16.2f} {c[key]:12.2f}")


if __name__ == "__main__":
    main()
