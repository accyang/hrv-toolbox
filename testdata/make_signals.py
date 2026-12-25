"""Generate the synthetic test signals in this folder.

Each file holds one RR-interval series in milliseconds, one value per line.
The files in the repository are the reference: this script only documents how
they were made (a different NumPy version could produce different random
numbers).

    python make_signals.py            # writes into the folder of this script
"""

import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def pink(n, rng):
    """1/f noise by shaping the spectrum of white noise; zero mean, unit SD."""
    spectrum = np.fft.rfft(rng.standard_normal(n))
    f = np.fft.rfftfreq(n)
    f[0] = f[1]
    x = np.fft.irfft(spectrum / np.sqrt(f), n)
    return (x - x.mean()) / x.std(ddof=1)


def simulated_rr(n, rng):
    """RR series with slow drift, a 0.1 Hz and a 0.25 Hz rhythm and 1/f noise.

    The rhythms are defined on beat time, so their power falls in the LF and
    HF bands when the mean interval is about 850 ms.
    """
    t = 0.0
    out = np.empty(n)
    noise = 25 * pink(n, rng)
    for i in range(n):
        value = (850 + 30 * np.sin(2 * np.pi * 0.10 * t) + 20 * np.sin(2 * np.pi * 0.25 * t)
                 + 40 * np.sin(2 * np.pi * 0.002 * t) + noise[i])
        out[i] = value
        t += value / 1000
    return out


def main():
    rng = np.random.default_rng(20261225)

    # A clean series stored as whole milliseconds, as most recorders provide.
    clean = np.rint(simulated_rr(3000, rng))
    np.savetxt(os.path.join(HERE, "rr_clean_3000.txt"), clean, fmt="%d")

    # The same kind of series with artefacts: missed beats (double length),
    # extra detections (short), an ectopic beat with its pause, and bad ends.
    art = np.rint(simulated_rr(3000, rng))
    for i in rng.choice(np.arange(50, 2950), 25, replace=False):
        art[i] = art[i] * 2                    # missed beat
    for i in rng.choice(np.arange(50, 2950), 25, replace=False):
        art[i] = 180                           # false detection
    for i in rng.choice(np.arange(50, 2940), 20, replace=False):
        art[i] = np.rint(art[i] * 0.6)         # premature beat
        art[i + 1] = np.rint(art[i + 1] * 1.4) # compensatory pause
    art[0] = 2500
    art[-1] = 400
    np.savetxt(os.path.join(HERE, "rr_artefact_3000.txt"), art, fmt="%d")

    # A series with fractional milliseconds, to test values that are not
    # whole numbers.
    frac = simulated_rr(1200, rng)
    frac[300] = 2100.5
    frac[301] = 250.25
    frac[700] = frac[700] * 1.35
    np.savetxt(os.path.join(HERE, "rr_fraction_1200.txt"), frac, fmt="%.17g")

    # A short series of the length of a five-minute recording.
    short = np.rint(simulated_rr(360, rng))
    np.savetxt(os.path.join(HERE, "rr_short_360.txt"), short, fmt="%d")


if __name__ == "__main__":
    main()
