"""Self-test of the hrvtoolbox package (Python).

Run from the ``python`` folder with either

    python -m unittest discover -s tests -v
    python -m pytest tests

The reference values in ``testdata/reference.json`` were computed with the
laboratory's earlier MATLAB scripts, so passing these tests means this release
reproduces their numbers.
"""

import json
import math
import os
import sys
import unittest

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
try:
    import hrvtoolbox as hrv
except ImportError:  # run from a source checkout without installing
    sys.path.insert(0, os.path.join(HERE, "..", "src"))
    import hrvtoolbox as hrv

try:
    from msentropy import msentropy
except ImportError:
    msentropy = None

TESTDATA = os.path.join(HERE, "..", "..", "testdata")


def load_signal(name):
    return np.loadtxt(os.path.join(TESTDATA, name))


def sinus_rr(n, base, amplitude, freq):
    """Intervals that follow base + amplitude*sin(2*pi*freq*t), t in seconds."""
    rr = np.empty(n)
    t = 0.0
    for i in range(n):
        rr[i] = base + amplitude * math.sin(2 * math.pi * freq * t)
        t += rr[i] / 1000
    return rr


def lcg(n):
    """Reproducible uniform numbers in (0, 1): the same sequence in MATLAB and Python."""
    u = np.empty(n)
    state = 12345
    for i in range(n):
        state = (16807 * state) % 2147483647
        u[i] = state / 2147483647
    return u


def std1(values):
    return float(np.std(np.asarray(values, dtype=float), ddof=1))


class ReferenceValues(unittest.TestCase):
    """Numbers of the laboratory's earlier MATLAB scripts."""

    def test_reference_cases(self):
        with open(os.path.join(TESTDATA, "reference.json"), encoding="utf-8") as f:
            ref = json.load(f)
        self.assertEqual(len(ref["cases"]), 4)
        for case in ref["cases"]:
            with self.subTest(signal=case["signal"]):
                rr = load_signal(case["signal"])
                want_clean = load_signal(case["cleaned"])
                rrf, valid = hrv.rroutlier(rr)
                self.assertEqual(rrf.shape, (case["n"],))
                np.testing.assert_allclose(rrf, want_clean, rtol=1e-12, atol=0)
                self.assertEqual(int(np.count_nonzero(~(rrf == rr))), case["changed"])
                s = hrv.hrv_summary(rr)
                self.assertEqual(s["valid"], valid)
                for key, text in case["expected"].items():
                    want = float(text)
                    self.assertLessEqual(abs(s[key] - want) / max(1.0, abs(want)), 1e-9,
                                         msg=f"{key}: {s[key]!r} against {want!r}")


class TimeDomain(unittest.TestCase):
    def test_hand_computed_series(self):
        rr = [800, 850, 780, 820]               # successive differences 50, -70, 40
        self.assertAlmostEqual(hrv.meanhr(rr), (75 + 60000 / 850 + 60000 / 780 + 60000 / 820) / 4, places=11)
        self.assertAlmostEqual(hrv.sdrr(rr), math.sqrt(2675 / 3), places=11)
        self.assertAlmostEqual(hrv.rmssd(rr), math.sqrt(3000), places=11)
        self.assertAlmostEqual(hrv.sdsd(rr), math.sqrt(13300 / 3), places=11)
        self.assertAlmostEqual(hrv.pnnx(rr, 50), 100 / 3, places=11)
        self.assertEqual(hrv.pnnx(rr, 20), 100.0)
        self.assertEqual(hrv.pnnx(rr), hrv.pnnx(rr, 50))
        self.assertEqual(hrv.pnnx(rr, 70), 0.0)
        self.assertAlmostEqual(hrv.sd1(rr), math.sqrt(13300 / 6), places=11)
        self.assertAlmostEqual(hrv.sd2(rr), math.sqrt(950 / 3), places=11)
        self.assertAlmostEqual(hrv.sd1(rr), hrv.sdsd(rr) / math.sqrt(2), places=11)
        self.assertEqual(hrv.sdrr(np.array(rr).reshape(-1, 1)), hrv.sdrr(rr))
        for value in (hrv.rmssd([800]), hrv.sd2([800]), hrv.pnnx([800], 50), hrv.sdsd([800])):
            self.assertTrue(math.isnan(value))
        self.assertTrue(math.isnan(hrv.rmssd(800)))             # one number is a series of one interval
        self.assertEqual(hrv.meanhr(800), 75.0)
        gap = [800, float("nan"), 820, 810]                     # a missing interval: undefined
        for value in (hrv.pnnx(gap, 50), hrv.pnnx(gap, 0), hrv.rmssd(gap), hrv.sdrr(gap)):
            self.assertTrue(math.isnan(value))

    def test_sdann_on_blocks_of_known_length(self):
        # Seven blocks of exactly 300 s, each with a constant interval.  The
        # intervals are multiples of 125 ms, so the time axis is exact.
        vals = [500, 750, 1000, 1250, 1500, 625, 2000]
        rr = np.concatenate([np.full(300000 // v, float(v)) for v in vals])
        self.assertAlmostEqual(hrv.sdann(rr), std1(vals), places=10)
        self.assertAlmostEqual(hrv.sdann(rr, 150), std1(vals + vals), places=10)
        self.assertTrue(math.isnan(hrv.sdann(rr[:600])))
        self.assertTrue(math.isnan(hrv.sdann(np.full(100, 800.0))))
        longer = np.concatenate([rr, np.full(100, 1000.0)])     # incomplete last segment
        self.assertAlmostEqual(hrv.sdann(longer), std1(vals), places=10)


class Cleaning(unittest.TestCase):
    def test_rroutlier(self):
        rr = np.full(300, 800.0)
        rr[[49, 99, 149]] = [1600, 200, 2000]    # doubled beat, too short, too long
        rr[199] = np.nan                         # missing
        rr[0], rr[299] = 2500, 100               # bad ends
        rrf, valid, replaced = hrv.rroutlier(rr, return_replaced=True)
        np.testing.assert_array_equal(rrf, np.full(300, 800.0))
        self.assertEqual(valid, 296 / 300)
        np.testing.assert_array_equal(np.flatnonzero(replaced), [0, 49, 99, 149, 199, 299])

        ramp = np.arange(800.0, 1200.0, 10.0)    # 40 beats, all within 20% of their median
        bad = ramp.copy()
        bad[9] = 2000
        np.testing.assert_array_equal(hrv.rroutlier(ramp)[0], ramp)
        np.testing.assert_array_equal(hrv.rroutlier(bad)[0], ramp)

        slow = np.full(50, 2000.0)               # slower than the default upper limit
        r1, v1 = hrv.rroutlier(slow)
        r2, v2 = hrv.rroutlier(slow, max_rr=2500)
        self.assertTrue(np.all(np.isnan(r1)))
        self.assertEqual(v1, 0.0)
        np.testing.assert_array_equal(r2, slow)
        self.assertEqual(v2, 1.0)

        step = np.full(60, 800.0)
        step[29] = 900                           # 12.5% above the median
        self.assertEqual(hrv.rroutlier(step)[1], 1.0)
        r4, v4 = hrv.rroutlier(step, threshold=0.1)
        self.assertEqual((v4, r4[29]), (59 / 60, 800.0))
        r5, v5 = hrv.rroutlier(step, window=5, min_rr=850)   # only the 900 ms beat is plausible
        self.assertEqual((r5[29], int(np.isnan(r5).sum()), v5), (900.0, 59, 1 / 60))

    def test_ends_that_cannot_be_filled_stay_missing(self):
        i = np.arange(1, 301)
        rr = 800 + 10 * np.sin(i / 5)
        head = rr.copy()
        head[:60] = 2000                         # no plausible interval near the start
        r, v = hrv.rroutlier(head)
        self.assertTrue(np.all(np.isnan(r[:60])))
        np.testing.assert_array_equal(r[60:], rr[60:])
        self.assertEqual(v, 240 / 300)
        tail = rr.copy()
        tail[240:] = 100                         # ... and near the end
        r, v = hrv.rroutlier(tail)
        self.assertTrue(np.all(np.isnan(r[240:])))
        np.testing.assert_array_equal(r[:240], rr[:240])
        self.assertEqual(v, 240 / 300)
        short = rr.copy()
        short[:40] = 2000                        # 40 beats: the start can still be filled
        r, v = hrv.rroutlier(short)
        self.assertTrue(np.all(np.isfinite(r)))
        self.assertEqual(v, 261 / 300)           # the first beat is set to the median and counts as kept
        np.testing.assert_array_equal(hrv.rroutlier(800)[0], [800.0])    # a single interval

    def test_moving_median_matches_a_direct_calculation(self):
        from hrvtoolbox import _core
        y = load_signal("rr_fraction_1200.txt")[:400].copy()
        y[[5, 6, 7, 120, 250]] = np.nan
        for k in (4, 5, 100, 101):
            before, after = (k // 2, k // 2 - 1) if k % 2 == 0 else ((k - 1) // 2, (k - 1) // 2)
            direct = np.array([np.nanmedian(y[max(0, i - before):i + after + 1]) for i in range(y.size)])
            np.testing.assert_array_equal(_core._movmedian(y, k), direct)


class FrequencyDomain(unittest.TestCase):
    def test_sinusoids_of_known_power(self):
        # An interval series that oscillates at 0.10 Hz with an amplitude of
        # 30 ms has a power of 30^2 / 2 = 450 ms^2, all of it in the LF band.
        # Linear interpolation of the tachogram attenuates it by about 4%.
        rr = sinus_rr(1400, 800, 30, 0.10)
        tp, vlf, lf, hf, ratio, f, pxx = hrv.hrv_psd(rr, return_spectrum=True)
        self.assertLess(abs(lf - 450) / 450, 0.06)
        self.assertGreater(lf / tp, 0.99)
        self.assertLess(hf, 1)
        self.assertLess(vlf, 1)
        self.assertEqual(len(hrv.hrv_psd(rr)), 5)
        t = np.cumsum(rr / 1000)
        n_points = int(math.floor((t[-1] - t[0]) * 4 + 1e-9)) + 1      # points of the 4 Hz tachogram
        self.assertEqual(f.shape[0], n_points // 2 + 1)
        self.assertEqual(pxx.shape, f.shape)
        self.assertEqual(f[0], 0.0)
        self.assertAlmostEqual(f[1], 4 / n_points, places=12)
        self.assertAlmostEqual(pxx[(f > 0) & (f <= 0.4)].sum() * (4 / n_points), tp, places=8)

        _, _, lf2, hf2, _ = hrv.hrv_psd(sinus_rr(1400, 800, 20, 0.25))
        self.assertTrue(100 < hf2 < 200)         # 0.25 Hz falls in the HF band
        self.assertLess(lf2, 1)

        self.assertLess(abs(hrv.hrv_psd(rr, segment=300)[2] - lf) / lf, 0.10)
        self.assertLess(abs(hrv.hrv_psd(rr, fs=2)[2] - lf) / lf, 0.05)

        self.assertTrue(all(math.isnan(v) for v in hrv.hrv_psd([800])))
        self.assertTrue(math.isnan(hrv.hrv_psd([800, 810, 0, 790, 805])[0]))     # an interval of zero

    def test_band_limits_belong_to_the_lower_band(self):
        # With 5-minute segments at 4 Hz, 0.04, 0.15 and 0.40 Hz are frequencies
        # of the spectrum.  Each belongs to the band below it.
        rr = load_signal("rr_clean_3000.txt")
        tp, vlf, lf, hf, _, f, pxx = hrv.hrv_psd(rr, segment=300, return_spectrum=True)
        self.assertEqual((f.size, f[12], f[45], f[120]), (601, 0.04, 0.15, 0.4))
        self.assertAlmostEqual(vlf, pxx[1:13].sum() / 300, places=9)
        self.assertAlmostEqual(lf, pxx[13:46].sum() / 300, places=9)
        self.assertAlmostEqual(hf, pxx[46:121].sum() / 300, places=9)
        self.assertAlmostEqual(tp, pxx[1:121].sum() / 300, places=9)
        for seconds, rate in ((60, 4), (120, 2), (600, 4), (300, 8)):
            f = hrv.hrv_psd(rr, segment=seconds, fs=rate, return_spectrum=True)[5]
            for edge in (0.04, 0.15, 0.4):
                k = round(edge * seconds)
                if abs(edge * seconds - k) < 1e-9:
                    self.assertEqual(f[k], edge, msg=f"{edge} Hz, {seconds} s at {rate} Hz")

    def test_series_without_variation_has_no_power(self):
        flat = np.full(600, 800.0)
        for kw in ({}, {"segment": 60}):
            out = hrv.hrv_psd(flat, **kw)
            self.assertEqual(out[:4], (0.0, 0.0, 0.0, 0.0))
            self.assertTrue(math.isnan(out[4]))
        s = hrv.hrv_summary(flat)
        self.assertEqual((s["sdnn"], s["rmssd"], s["tp"], s["hf"]), (0.0, 0.0, 0.0, 0.0))
        self.assertTrue(all(math.isnan(s[k]) for k in ("lf_hf", "lfnu", "hfnu", "sd1_sd2", "alpha1")))
        # a flat stretch inside a recording only lowers the average
        rr = np.concatenate([sinus_rr(700, 800, 30, 0.10), np.full(700, 800.0)])
        whole = hrv.hrv_psd(rr, segment=120)
        self.assertTrue(0 < whole[2] < hrv.hrv_psd(rr[:700], segment=120)[2])

    def test_spectrum_against_scipy(self):
        try:
            from scipy import signal
        except ImportError:
            self.skipTest("SciPy is not installed")
        # An independent implementation: SciPy's periodogram and Welch estimate
        # of the same 4 Hz tachogram, with the same detrending and window.
        bands = ((0, 0.4), (0.003, 0.04), (0.04, 0.15), (0.15, 0.4))
        for name in ("rr_clean_3000.txt", "rr_fraction_1200.txt", "rr_short_360.txt"):
            with self.subTest(signal=name):
                rr = load_signal(name)
                t = np.cumsum(rr / 1000)
                n_points = int(math.floor((t[-1] - t[0]) * 4 + 1e-9)) + 1
                yy = np.interp(t[0] + np.arange(n_points) / 4, t, rr)
                window = signal.windows.hann(n_points + 2)[1:-1]      # Hann without the zero end points
                f, pxx = signal.periodogram(yy, fs=4, window=window, detrend="linear")
                out = hrv.hrv_psd(rr, return_spectrum=True)
                np.testing.assert_allclose(out[5], f, rtol=1e-12, atol=1e-15)
                np.testing.assert_allclose(out[6], pxx, rtol=1e-6, atol=1e-9 * pxx.max())
                for value, (lo, hi) in zip(out[:4], bands):
                    want = pxx[(f > lo) & (f <= hi)].sum() * (4 / n_points)
                    self.assertLess(abs(value - want) / want, 1e-9)

                if n_points >= 2400:                                  # at least two 5-minute segments
                    f, pxx = signal.welch(yy, fs=4, window=signal.windows.hann(1202)[1:-1], nperseg=1200,
                                          noverlap=0, detrend="linear")
                    out = hrv.hrv_psd(rr, segment=300, return_spectrum=True)
                    np.testing.assert_allclose(out[6], pxx, rtol=1e-6, atol=1e-9 * pxx.max())

    def test_spline_follows_fast_rhythms_better(self):
        try:
            import scipy  # noqa: F401
        except ImportError:
            self.skipTest("SciPy is not installed")
        # 0.25 Hz at 20 ms is 200 ms^2; straight lines lose about a quarter of it.
        rr = sinus_rr(1400, 800, 20, 0.25)
        hf_linear = hrv.hrv_psd(rr)[3]
        hf_spline = hrv.hrv_psd(rr, interp="spline")[3]
        self.assertLess(abs(hf_spline - 200) / 200, 0.03)
        self.assertGreater(hf_spline, hf_linear)
        lf_spline = hrv.hrv_psd(sinus_rr(1400, 800, 30, 0.10), interp="spline")[2]
        self.assertLess(abs(lf_spline - 450) / 450, 0.01)
        self.assertTrue(math.isnan(hrv.hrv_psd([800, 810, 790], interp="spline")[0]))   # too few intervals
        short = hrv.hrv_psd(rr[:100], segment=300, return_spectrum=True)
        self.assertTrue(math.isnan(short[0]))
        self.assertEqual((short[5].size, short[6].size), (0, 0))


class Dfa(unittest.TestCase):
    def test_white_noise_random_walk_and_box_fit(self):
        u = lcg(4000) - 0.5                       # uncorrelated values
        a, a1, a2, n, f = hrv.hrv_dfa(u, return_curve=True)
        aw, aw1, aw2 = hrv.hrv_dfa(np.cumsum(u))  # random walk
        self.assertTrue(0.40 < a < 0.65)
        self.assertTrue(1.40 < aw < 1.60)
        self.assertGreater(aw1, 1.2)
        self.assertGreater(aw2, 1.3)
        np.testing.assert_array_equal(n, np.arange(4, 38))
        self.assertEqual(f.shape, (34,))
        self.assertTrue(np.all(f > 0))

        # F(n) against a straight-line fit of every box, one box at a time
        x = u[:500]
        y = np.cumsum(x - x.mean())
        for ni in (4, 7, 16, 37):
            boxes = 500 // ni
            ss = 0.0
            for b in range(boxes):
                seg = y[b * ni:(b + 1) * ni]
                t = np.arange(1, ni + 1)
                ss += float(np.sum((seg - np.polyval(np.polyfit(t, seg, 1), t)) ** 2))
            fi = hrv.hrv_dfa(x, scales=[ni], return_curve=True)[4][0]
            self.assertLess(abs(fi - math.sqrt(ss / (boxes * ni))) / fi, 1e-9)

        def slope(lo, hi):
            use = (n >= lo) & (n <= hi)
            return float(np.polyfit(np.log(n[use]), np.log(f[use]), 1)[0])

        self.assertAlmostEqual(a1, slope(4, 11), places=12)
        self.assertAlmostEqual(a2, slope(12, 37), places=12)
        self.assertTrue(all(math.isfinite(v) for v in
                            hrv.hrv_dfa(u, scales=range(4, 65), alpha1=(4, 16), alpha2=(16, 64))))
        c, c1, c2 = hrv.hrv_dfa(u[:10])           # too short for the long-term exponent
        self.assertTrue(math.isfinite(c) and math.isfinite(c1) and math.isnan(c2))


class Summary(unittest.TestCase):
    def test_summary(self):
        rr = load_signal("rr_artefact_3000.txt")
        s = hrv.hrv_summary(rr)
        x, valid = hrv.rroutlier(rr)
        self.assertEqual(list(s), [
            "n", "duration", "valid", "meanhr", "meanrr", "sdnn", "sdann", "rmssd", "sdsd", "pnn20", "pnn50",
            "sd1", "sd2", "sd1_sd2", "tp", "vlf", "lf", "hf", "lf_hf", "lfnu", "hfnu", "alpha", "alpha1", "alpha2",
            "sampen", "mse_1_5", "mse_6_10"])
        self.assertEqual((s["n"], s["valid"]), (3000, valid))
        self.assertAlmostEqual(s["duration"], x.sum() / 1000, places=9)
        for key, value in (("meanhr", hrv.meanhr(x)), ("meanrr", float(x.mean())), ("sdnn", hrv.sdrr(x)),
                           ("sdann", hrv.sdann(x)), ("rmssd", hrv.rmssd(x)), ("sdsd", hrv.sdsd(x)),
                           ("pnn20", hrv.pnnx(x, 20)), ("pnn50", hrv.pnnx(x, 50)), ("sd1", hrv.sd1(x)),
                           ("sd2", hrv.sd2(x)), ("sd1_sd2", hrv.sd1(x) / hrv.sd2(x))):
            self.assertEqual(s[key], value, msg=key)
        self.assertEqual((s["tp"], s["vlf"], s["lf"], s["hf"], s["lf_hf"]), hrv.hrv_psd(x))
        self.assertAlmostEqual(s["lfnu"] + s["hfnu"], 100, places=10)
        self.assertAlmostEqual(s["lfnu"], 100 * s["lf"] / (s["lf"] + s["hf"]), places=10)
        self.assertEqual((s["alpha"], s["alpha1"], s["alpha2"]), hrv.hrv_dfa(x))

        raw = hrv.hrv_summary(rr, clean=False)
        self.assertTrue(math.isnan(raw["valid"]))
        self.assertEqual(raw["sdnn"], hrv.sdrr(rr))
        seg = hrv.hrv_summary(rr, segment=300)
        self.assertEqual((seg["tp"], seg["lf"]), hrv.hrv_psd(x, segment=300)[0:3:2])
        self.assertEqual(seg["sdnn"], s["sdnn"])

        # a recording that starts with noise: the part that cannot be cleaned is left out
        noisy = load_signal("rr_clean_3000.txt")
        noisy[:80] = 2500
        cleaned = hrv.rroutlier(noisy)[0]
        kept = cleaned[~np.isnan(cleaned)]
        head = hrv.hrv_summary(noisy)
        same = hrv.hrv_summary(kept, clean=False)
        self.assertEqual((head["n"], kept.size), (2920, 2920))
        self.assertEqual(head["valid"], 2920 / 3000)
        for key in ("duration", "sdnn", "rmssd", "pnn50", "hf", "alpha1"):
            self.assertEqual(head[key], same[key], msg=key)

        if msentropy is None:
            self.assertTrue(all(math.isnan(s[k]) for k in ("sampen", "mse_1_5", "mse_6_10")))
        else:
            e = msentropy(x, 2, 0.15, 10)
            self.assertEqual(s["sampen"], e[0])
            self.assertAlmostEqual(s["mse_1_5"], e[:5].mean(), places=12)
            self.assertAlmostEqual(s["mse_6_10"], e[5:].mean(), places=12)


class InputChecking(unittest.TestCase):
    def test_invalid_input_is_rejected(self):
        rr = load_signal("rr_short_360.txt")
        bad_calls = [
            lambda: hrv.sdrr([]),
            lambda: hrv.sdrr(np.array(["a", "b"])),
            lambda: hrv.rmssd(np.ones((3, 3))),
            lambda: hrv.meanhr(rr + 1j),
            lambda: hrv.pnnx(rr, -1),
            lambda: hrv.pnnx(rr, [20, 50]),
            lambda: hrv.sdann(rr, 0),
            lambda: hrv.rroutlier(rr, window=2.5),
            lambda: hrv.rroutlier(rr, treshold=0.2),
            lambda: hrv.hrv_psd(rr, fs=0),
            lambda: hrv.hrv_psd(rr, segment=-300),
            lambda: hrv.hrv_psd(rr, interp="cubic"),
            lambda: hrv.hrv_dfa(rr, scales=[2, 4, 8]),
            lambda: hrv.hrv_dfa(rr, alpha1=(11, 4)),
            lambda: hrv.hrv_summary({"rr": rr}),
        ]
        for i, call in enumerate(bad_calls):
            with self.subTest(call=i):
                with self.assertRaises((ValueError, TypeError)):
                    call()


if __name__ == "__main__":
    unittest.main(verbosity=2)
