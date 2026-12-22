import cmath
import math
import unittest
from fractions import Fraction as F
from itertools import product

from ptpa.core import (
    Quad, beat_visibility, best_l1, census_spectra, filter_throughput,
    greedy_codebook, max_concentration, overlap2, phase_noise_purity,
    phase_noise_visibility, ramp, spectrum, switching_visibility,
    visibility_values, walsh_codes, welch_bound,
)

ENV = [1, 2, 3, 4, 4, 3, 2, 1]


def numeric_spectrum(profile, m, envelope=None):
    n = len(profile)
    a = envelope or [1] * n
    den = n * sum(x * x for x in a)
    out = []
    for k in range(n):
        s = sum(a[j] * cmath.exp(2j * math.pi * (profile[j] / m - j * k / n))
                for j in range(n))
        out.append(abs(s) ** 2 / den)
    return out


class TestQuad(unittest.TestCase):
    def test_arithmetic_and_sign(self):
        self.assertEqual(Quad(1, 1) * Quad(1, -1), Quad(-1))
        self.assertEqual(Quad(3, -2).sign(), 1)   # 3 > 2 sqrt2
        self.assertEqual(Quad(7, -5).sign(), -1)  # 7 < 5 sqrt2
        self.assertEqual(abs(Quad(1, -1)), Quad(-1, 1))
        self.assertTrue(Quad(1, 1) > Quad(2))
        self.assertEqual(Quad(1, 1) / Quad(1, -1), Quad(-3, -2))


class TestSpectrum(unittest.TestCase):
    def test_matches_numeric_oracle(self):
        for profile, m, env in [((0, 1, 2, 3, 0, 1, 2, 3), 4, None),
                                ((0, 3, 1, 4, 7, 2, 5, 6), 8, None),
                                ((0, 1, 0, 2, 3, 1, 0, 2), 4, ENV),
                                ((0, 1, 2, 3), 4, None)]:
            exact = spectrum(profile, m, env)
            for x, y in zip(exact, numeric_spectrum(profile, m, env)):
                self.assertAlmostEqual(float(x), y, places=12)

    def test_lossless_parseval(self):
        for tail in product(range(4), repeat=3):
            spec = spectrum((0,) + tail + (1, 2, 3, 0), 4, ENV)
            total = Quad(0)
            for x in spec:
                total = total + x
            self.assertEqual(total, Quad(1))

    def test_flat_and_ramp_are_delta(self):
        self.assertEqual(spectrum((0,) * 8, 4)[0], Quad(1))
        self.assertEqual(spectrum(ramp(8, 1, 8), 8)[1], Quad(1))
        self.assertEqual(spectrum(ramp(8, 2, 4), 4)[2], Quad(1))

    def test_census_counts(self):
        self.assertEqual(len(census_spectra(4, 4)), 15)
        self.assertEqual(len(census_spectra(8, 2)), 18)
        c = census_spectra(8, 4)
        self.assertEqual(len(c), 875)
        self.assertEqual(sum(c.values()), 4 ** 7)

    def test_uniform_spectrum_exactly_reachable(self):
        dist, prof, spec = best_l1(8, 4, [F(1, 8)] * 8)
        self.assertEqual(dist, Quad(0))
        self.assertTrue(all(x == Quad(F(1, 8)) for x in spec))

    def test_half_half_opposite_exact_adjacent_not(self):
        dist, _, _ = best_l1(8, 4, [F(1, 2)] + [F(0)] * 3 + [F(1, 2)] + [F(0)] * 3)
        self.assertEqual(dist, Quad(0))
        dist, prof, spec = best_l1(8, 4, [F(1, 2), F(1, 2)] + [F(0)] * 6)
        self.assertEqual(dist, Quad(F(3, 4), F(-1, 8)))  # 3/4 - sqrt2/8

    def test_triangular_target(self):
        tri = [F(1, 16), F(2, 16), F(3, 16), F(4, 16),
               F(3, 16), F(2, 16), F(1, 16), F(0)]
        dist, _, _ = best_l1(8, 4, tri)
        self.assertEqual(dist, Quad(F(7, 16), F(-1, 8)))

    def test_envelope_caps_concentration(self):
        self.assertEqual(max_concentration(ENV), F(5, 6))
        self.assertEqual(max_concentration([1] * 8), F(1))
        dist, _, spec = best_l1(8, 4, [F(1)] + [F(0)] * 7, envelope=ENV)
        self.assertEqual(spec[0], Quad(F(5, 6)))
        self.assertEqual(dist, Quad(F(1, 3)))
        dist, _, _ = best_l1(8, 4, [F(1, 8)] * 8, envelope=ENV)
        self.assertEqual(dist, Quad(F(1, 4), F(1, 60)))


class TestVisibility(unittest.TestCase):
    def test_quantisation_gaps(self):
        v4 = visibility_values(8, 4)
        self.assertEqual(len(v4), 15)
        self.assertEqual(sum(v4.values()), 4 ** 8)
        below = max(x for x in v4 if x < Quad(1))
        self.assertEqual(below, Quad(F(25, 32)))  # nothing in (25/32, 1)
        v8 = visibility_values(8, 8)
        self.assertEqual(len(v8), 156)
        self.assertEqual(sum(v8.values()), 8 ** 8)
        below = max(x for x in v8 if x < Quad(1))
        self.assertEqual(below, Quad(F(25, 32), F(7, 64)))  # ~0.9359

    def test_closest_to_abstract_numbers(self):
        v8 = visibility_values(8, 8)
        closest = min(v8, key=lambda x: abs(float(x) - 0.212))
        self.assertEqual(closest, Quad(F(1, 8), F(1, 16)))  # 0.21339
        closest = min(v8, key=lambda x: abs(float(x) - 0.912))
        self.assertEqual(closest, Quad(F(5, 8), F(3, 16)))  # 0.89016

    def test_overlap_matches_visibility(self):
        self.assertEqual(overlap2((0,) * 8, (0,) * 7 + (1,), 4), Quad(F(25, 32)))
        self.assertEqual(overlap2((0,) * 8, ramp(8, 1, 8), 8), Quad(0))

    def test_switching_transient(self):
        self.assertEqual(switching_visibility(8, 0), (Quad(0), Quad(0)))
        self.assertEqual(switching_visibility(8, 8), (Quad(1), Quad(1)))
        lo, hi = switching_visibility(8, 7)
        self.assertEqual(lo, Quad(F(9, 16)))  # lagging pixel holds phase pi
        self.assertEqual(hi, Quad(1))         # lagging pixel held phase 0

    def test_beats(self):
        hh = (0, 1) * 4  # half-half spectrum in bins 0 and 4
        self.assertEqual([beat_visibility(hh, hh, 4, t) for t in range(4)],
                         [Quad(1), Quad(0), Quad(1), Quad(0)])
        # disjoint delta spectra: no beats at any delay
        self.assertTrue(all(beat_visibility((0,) * 8, ramp(8, 1, 8), 8, t)
                            == Quad(0) for t in range(8)))
        # envelope overlap revives beats, decaying to 0 at tau = 4
        vals = [beat_visibility((0,) * 8, ramp(8, 1, 8), 8, t, ENV)
                for t in range(5)]
        self.assertEqual(vals[0], Quad(F(5, 36), F(7, 72)))
        self.assertEqual(vals[4], Quad(0))
        self.assertTrue(all(vals[i] > vals[i + 1] for i in range(4)))


class TestCodesAndBounds(unittest.TestCase):
    def test_filter_throughput(self):
        self.assertEqual(filter_throughput([1] + [0] * 7, 8), F(1, 8))
        self.assertEqual(filter_throughput([F(1, 2), F(1, 2)] + [0] * 6, 8),
                         F(1, 4))
        self.assertEqual(filter_throughput([F(1, 8)] * 8, 8), F(1))

    def test_welch_bound_blocks_50_codes_at_n8(self):
        self.assertEqual(welch_bound(8, 50), F(3, 28))
        self.assertGreater(welch_bound(8, 50), F(1, 10))
        self.assertEqual(welch_bound(8, 36), F(1, 10))  # K <= 35 necessary
        self.assertLess(welch_bound(9, 50), F(1, 10))

    def test_walsh_codes_orthogonal(self):
        codes = walsh_codes(8)
        self.assertEqual(len(codes), 8)
        for i, a in enumerate(codes):
            for b in codes[i + 1:]:
                self.assertEqual(overlap2(a, b, 2), Quad(0))

    def test_greedy_codebook_average_criterion(self):
        codes, avg = greedy_codebook()
        self.assertEqual(len(codes), 32)
        self.assertLess(avg, F(1, 10))
        self.assertGreaterEqual(avg, welch_bound(8, 32))
        # average criterion tolerates terrible pairs
        worst = max(overlap2(a, b, 4) for i, a in enumerate(codes)
                    for b in codes[i + 1:])
        self.assertEqual(worst, Quad(F(9, 16)))

    def test_greedy_codebook_max_criterion(self):
        codes, avg = greedy_codebook(max_limit=F(1, 10), trials=20)
        self.assertEqual(len(codes), 9)
        for i, a in enumerate(codes):
            for b in codes[i + 1:]:
                self.assertLess(overlap2(a, b, 4), Quad(F(1, 10)))


class TestPhaseNoise(unittest.TestCase):
    def test_visibility_vs_purity(self):
        # iid +-pi/2 errors with total probability e: mu = 1 - e
        for e, v_expect in [(F(1, 50), F(19307, 20000)),
                            (F(1, 20), F(2927, 3200)),
                            (F(1, 10), F(667, 800))]:
            mu2 = (1 - e) ** 2
            self.assertEqual(phase_noise_visibility(8, mu2), v_expect)
            self.assertLess(phase_noise_purity(8, mu2),
                            phase_noise_visibility(8, mu2))

    def test_noise_formula_against_enumeration(self):
        # enumerate all 3^4 error patterns for n=4, e=1/5 exactly
        e = F(1, 5)
        probs = {0: 1 - e, 1: e / 2, 3: e / 2}  # exponents mod 4
        total = Quad(0)
        for pat in product(probs, repeat=4):
            w = F(1)
            for x in pat:
                w *= probs[x]
            total = total + overlap2((0,) * 4, pat, 4) * w
        self.assertEqual(total, Quad(phase_noise_visibility(4, (1 - e) ** 2)))


if __name__ == "__main__":
    unittest.main()
