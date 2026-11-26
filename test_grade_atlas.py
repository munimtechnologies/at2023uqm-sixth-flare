# Copyright 2026 Munim, Inc.
# SPDX-License-Identifier: Apache-2.0
# Made with AI agents working in MV2's name.
"""Tests of the frozen AT2023uqm grading rules on synthetic ATLAS-like data (standard library only)."""
import math
import unittest

import grade_atlas as g

HEADER = "###MJD m dm uJy duJy F err chi/N RA Dec x y maj min phi apfit mag5sig Sky Obs"


class LCG:
    def __init__(self, seed=12345):
        self.s = seed

    def u(self):
        self.s = (1103515245 * self.s + 12345) % (2 ** 31)
        return self.s / float(2 ** 31)

    def gauss(self):
        return sum(self.u() for _ in range(12)) - 6.0


def flare(t, peak1, amp, width=6.0, sep=20.0):
    if amp == 0:
        return 0.0
    return amp * (math.exp(-((t - peak1) ** 2) / (2 * width ** 2))
                  + math.exp(-((t - peak1 - sep) ** 2) / (2 * width ** 2)))


def in_conjunction(t):
    d = (t - 61100.0) % 365.25
    return d < 20 or d > 345.25


def synth(a4=60.0, a5=100.0, a6=170.0, p6=61280.0, drop=None, end=61360.0, seed=7):
    rng = LCG(seed)
    lines = [HEADER]
    t = 60000.0
    k = 0
    while t <= end:
        if not in_conjunction(t) and not (drop and drop[0] <= t <= drop[1]):
            model = 5.0 + flare(t, 60226.0, a4) + flare(t, 60753.0, a5) + flare(t, p6, a6)
            for j in range(4):
                tt = t + 0.3 + 0.02 * j
                f = model + 15.0 * rng.gauss()
                lines.append("%.5f 19.0 0.1 %.2f 15.00 o 0 1.2 347.66 34.90 1 1 2 2 0 -0.4 19.6 19.9 01a"
                             % (tt, f))
            if k % 2 == 0:
                for j in range(2):
                    tt = t + 0.4 + 0.02 * j
                    f = model + 20.0 * rng.gauss()
                    lines.append("%.5f 19.0 0.1 %.2f 20.00 c 0 1.1 347.66 34.90 1 1 2 2 0 -0.4 19.8 21.0 02a"
                                 % (tt, f))
        t += 2.0
        k += 1
    return "\n".join(lines) + "\n"


class TestParsing(unittest.TestCase):
    def test_parse_and_clean(self):
        text = "\n".join([
            HEADER,
            "61280.30000 18.5 0.05 150.0 10.0 o 0 1.0 347.66 34.90 1 1 2 2 0 -0.4 19.5 19.9 01a",
            "61280.31000 18.5 0.05 150.0 10.0 o 1 1.0 347.66 34.90 1 1 2 2 0 -0.4 19.5 19.9 01a",
            "61280.32000 18.5 0.05 150.0 10.0 o 0 1.0 347.66 34.90 1 1 2 2 0 -0.4 16.0 19.9 01a",
            "61280.33000 18.5 0.05 150.0 10.0 o 0 25.0 347.66 34.90 1 1 2 2 0 -0.4 19.5 19.9 01a",
            "61280.34000 18.5 0.05 150.0 0.0 o 0 1.0 347.66 34.90 1 1 2 2 0 -0.4 19.5 19.9 01a",
            "61280.35000 18.5 0.05 150.0 10.0 c 0 1.0 347.66 34.90 1 1 2 2 0 -0.4 19.5 19.9 02a",
        ])
        rows = g.parse_atlas(text)
        self.assertEqual(len(rows), 6)
        self.assertEqual(rows[0]["f"], "o")
        self.assertAlmostEqual(rows[0]["ujy"], 150.0)
        kept = g.clean(rows)
        self.assertEqual([r["mjd"] for r in kept], [61280.3, 61280.35])

    def test_nightly_binning(self):
        rows = [{"mjd": 100.30, "ujy": 10.0, "dujy": 2.0, "f": "o"},
                {"mjd": 100.32, "ujy": 20.0, "dujy": 2.0, "f": "o"},
                {"mjd": 101.30, "ujy": 50.0, "dujy": 1.0, "f": "o"},
                {"mjd": 103.30, "ujy": 30.0, "dujy": 1.0, "f": "o"},
                {"mjd": 103.31, "ujy": 30.0, "dujy": 1.0, "f": "o"}]
        b = g.nightly(rows, "o")
        self.assertEqual(len(b), 2)  # the single-exposure night is dropped
        self.assertAlmostEqual(b[0][1], 15.0)
        self.assertAlmostEqual(b[0][2], math.sqrt(2.0))
        self.assertEqual(b[1][3], 2)


class TestLabels(unittest.TestCase):
    def test_timing_and_ratio(self):
        self.assertEqual(g.timing_label(61240.0), "EARLY")
        self.assertEqual(g.timing_label(61270.0), "ON_SCHEDULE")
        self.assertEqual(g.timing_label(61295.0), "LATE")
        self.assertEqual(g.ratio_label(1.7), "GROWING")
        self.assertEqual(g.ratio_label(1.0), "SIMILAR")
        self.assertEqual(g.ratio_label(0.4), "FAINTER")

    def test_detect_needs_three_nights_in_40_days(self):
        ex = [{"mjd": 61270.3, "excess": 60, "sigma": 10, "z": 6.0},
              {"mjd": 61330.3, "excess": 60, "sigma": 10, "z": 6.0},
              {"mjd": 61340.3, "excess": 60, "sigma": 10, "z": 6.0}]
        self.assertFalse(g.detect(ex)[0])
        ex.append({"mjd": 61335.3, "excess": 60, "sigma": 10, "z": 6.0})
        det, onset, _ = g.detect(ex)
        self.assertTrue(det)
        self.assertAlmostEqual(onset, 61330.3)


class TestFullGrade(unittest.TestCase):
    def test_on_schedule_growing(self):
        r = g.grade(synth(a6=170.0, p6=61280.0))
        self.assertTrue(r["gate_g0_data_reach"])
        self.assertTrue(r["gate_g1_controls"])
        self.assertEqual(r["outcome"], "FLARE6_SEEN")
        self.assertEqual(r["timing"], "ON_SCHEDULE")
        self.assertEqual(r["amplitude_filter"], "o")
        self.assertEqual(r["brightness"], "GROWING")
        self.assertGreater(r["ratio_6_to_5"], 1.4)
        self.assertLess(r["ratio_6_to_5"], 2.0)

    def test_similar_and_late(self):
        r = g.grade(synth(a6=100.0, p6=61305.0))
        self.assertEqual(r["outcome"], "FLARE6_SEEN")
        self.assertEqual(r["timing"], "LATE")
        self.assertEqual(r["brightness"], "SIMILAR")

    def test_early(self):
        r = g.grade(synth(a6=170.0, p6=61238.0))
        self.assertEqual(r["outcome"], "FLARE6_SEEN")
        self.assertEqual(r["timing"], "EARLY")

    def test_missing(self):
        r = g.grade(synth(a6=0.0))
        self.assertEqual(r["outcome"], "FLARE6_MISSING")
        self.assertTrue(r["coverage"]["ok"])
        self.assertLess(r["upper_limit_ratio_to_flare5"], 0.5)

    def test_not_covered(self):
        r = g.grade(synth(a6=0.0, drop=(61240.0, 61330.0)))
        self.assertEqual(r["outcome"], "NOT_COVERED")

    def test_ungradable_without_control(self):
        r = g.grade(synth(a4=0.0))
        self.assertFalse(r["gate_g1_controls"])
        self.assertEqual(r["outcome"], "UNGRADABLE")

    def test_ungradable_short_data(self):
        r = g.grade(synth(end=61300.0))
        self.assertFalse(r["gate_g0_data_reach"])
        self.assertEqual(r["outcome"], "UNGRADABLE")


if __name__ == "__main__":
    unittest.main()
