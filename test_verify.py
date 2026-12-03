#!/usr/bin/env python3
"""Unit, independent enclosure, CLI, and tamper-resistance tests for verify.py."""

from collections import defaultdict
import copy
from fractions import Fraction
import hashlib
from itertools import combinations_with_replacement
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from flint import arb, ctx

import verify as verifier

REPO_ROOT = Path(__file__).resolve().parent
DERIV_CERT_PATH = REPO_ROOT / "derivative-certificate.json"
LEGACY_CERT_PATH = REPO_ROOT / "certificate.json"
SHA256SUMS_PATH = REPO_ROOT / "SHA256SUMS"
VERIFY_SCRIPT = REPO_ROOT / "verify.py"

DERIV_EXPECTED_SHA256 = "79edbd4288f9c7a7efbc6d177b60aca3dea80306d3511c9f5fb7fc2faa4c3810"
LEGACY_EXPECTED_SHA256 = "1fff9ec465ae1012592039142c9406948cc046ec2c3ebaafbea2fd9c8f696249"

DERIV_BOUND = Fraction(14843, 100000)
LEGACY_BOUND = Fraction(93, 625)


def load_certificate(path):
    return json.loads(path.read_text(), parse_float=Fraction)


def fraction_to_arb(value):
    value = Fraction(value)
    return arb(value.numerator) / arb(value.denominator)


def reduce_boolean_certificate(testcase, cert, expected_bound, expected_cuts):
    """Independently validate all Boolean cuts and return exact reduced terms."""
    constant = Fraction(cert["constant"])
    unit = Fraction(cert["unit"])
    cosine = Fraction(cert.get("cosine", 0))
    testcase.assertEqual(constant, expected_bound)
    testcase.assertEqual(len(cert["cuts"]), expected_cuts)

    coeffs = defaultdict(Fraction, {Fraction(0): constant, Fraction(1): unit})
    for cut in cert["cuts"]:
        weight = Fraction(cut["weight"])
        testcase.assertGreaterEqual(weight, 0)
        testcase.assertEqual(cut["kind"], "boolean")
        pts = [tuple(map(Fraction, p)) for p in cut["points"]]
        divisor, raw_coeffs = cut["data"]
        divisor = Fraction(divisor)
        testcase.assertGreater(divisor, 0)
        pairs = list(combinations_with_replacement(range(len(pts)), 2))
        cut_coeffs = list(map(Fraction, raw_coeffs))
        testcase.assertEqual(len(cut_coeffs), len(pairs))
        for mask in range(1 << len(pts)):
            total = sum(
                c
                for (i, j), c in zip(pairs, cut_coeffs)
                if ((mask >> i) & 1) and ((mask >> j) & 1)
            )
            testcase.assertGreaterEqual(total, 0)
        for (i, j), c in zip(pairs, cut_coeffs):
            dist_sq = sum((x - y) ** 2 for x, y in zip(pts[i], pts[j])) / divisor
            coeffs[dist_sq] -= weight * c

    h_zero = cosine + sum(coeffs.values())
    testcase.assertGreaterEqual(h_zero, 1)
    asymptote = coeffs.pop(Fraction(0))
    tail_floor = asymptote - abs(cosine)
    testcase.assertGreater(tail_floor, 0)
    return asymptote, cosine, tail_floor, coeffs


class TestCertificatesAndVerifier(unittest.TestCase):
    def setUp(self):
        ctx.prec = 128

    def test_certificate_checksums_match_sha256sums(self):
        lines = [
            line.strip()
            for line in SHA256SUMS_PATH.read_text().splitlines()
            if line.strip()
        ]
        for path, expected in (
            (DERIV_CERT_PATH, DERIV_EXPECTED_SHA256),
            (LEGACY_CERT_PATH, LEGACY_EXPECTED_SHA256),
        ):
            with self.subTest(certificate=path.name):
                digest = hashlib.sha256(path.read_bytes()).hexdigest()
                self.assertEqual(digest, expected)
                self.assertIn(f"{expected}  {path.name}", lines)

    def test_cli_verifies_derivative_certificate(self):
        result = subprocess.run(
            [sys.executable, "-I", str(VERIFY_SCRIPT), str(DERIV_CERT_PATH), "--bound", "14843/100000"],
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(result.returncode, 0, msg=result.stderr)
        self.assertIn(
            "Verified 112 cuts, 806 positive radii, 34757 intervals, and the tail from 32768",
            result.stdout,
        )
        self.assertIn("m_1(R^3) <= 14843/100000 <= 14843/100000", result.stdout)

    def test_cli_verifies_legacy_certificate(self):
        result = subprocess.run(
            [sys.executable, "-I", str(VERIFY_SCRIPT), str(LEGACY_CERT_PATH), "--bound", "0.148800"],
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(result.returncode, 0, msg=result.stderr)
        self.assertIn(
            "Verified 11 cuts, 89 positive radii, 1259 intervals, and the tail from 1024",
            result.stdout,
        )
        self.assertIn("m_1(R^3) <= 93/625 <= 93/625", result.stdout)

    def test_cli_rejects_stricter_bounds(self):
        for path, strict_bound in (
            (DERIV_CERT_PATH, "0.148429"),
            (LEGACY_CERT_PATH, "0.148799"),
        ):
            with self.subTest(certificate=path.name, bound=strict_bound):
                result = subprocess.run(
                    [sys.executable, "-I", str(VERIFY_SCRIPT), str(path), "--bound", strict_bound],
                    capture_output=True,
                    text=True,
                    check=False,
                )
                self.assertEqual(result.returncode, 1)
                self.assertIn("Dual objective exceeds the requested bound", result.stderr)

    def test_independent_arb_ball_enclosure_crosscheck_legacy(self):
        """Independently verify certificate.json via direct Arb ball enclosures."""
        cert = load_certificate(LEGACY_CERT_PATH)
        asymptote, cosine, tail_floor, coeffs = reduce_boolean_certificate(
            self, cert, LEGACY_BOUND, 11
        )
        self.assertEqual(cosine, 0)

        terms = [
            (fraction_to_arb(d2).sqrt(), fraction_to_arb(c))
            for d2, c in sorted(coeffs.items())
            if c != 0
        ]
        self.assertEqual(len(terms), 89)

        asymptote_arb = fraction_to_arb(asymptote)
        tail_mass = sum((abs(c) / r for r, c in terms), arb(0))
        tail_start = 1024
        self.assertTrue(fraction_to_arb(tail_floor) * tail_start > tail_mass)

        def certify_ball(lo, hi, depth=20):
            t_ball = fraction_to_arb(lo).union(fraction_to_arb(hi))
            enclosure = asymptote_arb + sum(c * (r * t_ball).sinc() for r, c in terms)
            if enclosure > 0:
                return 1
            if enclosure < 0:
                self.fail(f"Negative spectral enclosure on [{lo}, {hi}]")
            if depth == 0:
                self.fail(f"Could not certify ball enclosure on [{lo}, {hi}]")
            mid = (lo + hi) / 2
            return certify_ball(lo, mid, depth - 1) + certify_ball(mid, hi, depth - 1)

        certified_balls = sum(
            certify_ball(Fraction(t), Fraction(t + 1)) for t in range(tail_start)
        )
        self.assertGreater(certified_balls, tail_start)

    def test_independent_midpoint_taylor_crosscheck_derivative(self):
        """Independently verify derivative-certificate.json via midpoint quadratic Taylor bounds."""
        cert = load_certificate(DERIV_CERT_PATH)
        asymptote, cosine, tail_floor, coeffs = reduce_boolean_certificate(
            self, cert, DERIV_BOUND, 112
        )

        terms = [
            (fraction_to_arb(d2).sqrt(), fraction_to_arb(c))
            for d2, c in sorted(coeffs.items())
            if c != 0
        ]
        self.assertEqual(len(terms), 806)

        asymptote_arb = fraction_to_arb(asymptote)
        cosine_arb = fraction_to_arb(cosine)
        tail_floor_arb = fraction_to_arb(tail_floor)
        tail_mass = sum((abs(c) / r for r, c in terms), arb(0))
        tail_start = 32768
        self.assertTrue(tail_floor_arb * tail_start > tail_mass)

        # Global third-derivative bound: |(b cos(t))'''| <= |b| and |(c sinc(rt))'''| <= |c| r^3 / 4.
        global_m3 = abs(cosine_arb) + sum((abs(c) * r ** 3 / 4 for r, c in terms), arb(0))
        # Decaying third-derivative bound for t >= u > 0:
        # |(sinc(rt))'''| <= r^2 / u + 3 r / u^2 + 6 / u^3 + 6 / (r u^4).
        s_r2 = sum((abs(c) * r * r for r, c in terms), arb(0))
        s_r1 = sum((abs(c) * r for r, c in terms), arb(0))
        s_r0 = sum((abs(c) for _, c in terms), arb(0))

        def m3_bound(lo):
            if lo <= 0:
                return global_m3
            u = fraction_to_arb(lo)
            decaying = abs(cosine_arb) + (s_r2 + (3 * s_r1 + (6 * s_r0 + 6 * tail_mass / u) / u) / u) / u
            return decaying if decaying < global_m3 else global_m3

        def jets(t_val):
            # Evaluate H(t), H'(t), H''(t) directly from sin and cos (no arb.sinc).
            t = fraction_to_arb(t_val)
            c0 = asymptote_arb + cosine_arb * t.cos()
            c1 = -cosine_arb * t.sin()
            c2 = -cosine_arb * t.cos()
            inv_t = 1 / t
            inv_t2 = inv_t * inv_t
            inv_t3 = inv_t2 * inv_t
            for r, coef in terms:
                x = r * t
                sx = x.sin()
                cx = x.cos()
                inv_r = 1 / r
                c0 += coef * sx * inv_r * inv_t
                c1 += coef * (cx * inv_t - sx * inv_r * inv_t2)
                c2 += coef * (-r * sx * inv_t - 2 * cx * inv_t2 + 2 * sx * inv_r * inv_t3)
            return c0, c1, c2 / 2

        def quadratic_min_lower(c0, c1, q2, delta):
            # Rigorous lower bound on c0 + c1*x + q2*x^2 over x in [-delta, delta].
            left = c0 - c1 * delta + q2 * delta * delta
            right = c0 + c1 * delta + q2 * delta * delta
            if q2 <= 0:
                return left if left < right else right
            if q2 > 0:
                if c1 >= 2 * q2 * delta:
                    return left
                if c1 <= -2 * q2 * delta:
                    return right
                return c0 - (c1 * c1) / (4 * q2)
            return c0 - abs(c1) * delta - abs(q2) * delta * delta

        def certify_taylor(lo, hi, cell_m3, depth=20):
            mid = (lo + hi) / 2
            delta = fraction_to_arb((hi - lo) / 2)
            c0, c1, q2 = jets(mid)
            if c0 < 0:
                self.fail(f"Negative spectral value at midpoint {mid}")
            rem = cell_m3 * (delta ** 3) / 6
            if quadratic_min_lower(c0, c1, q2, delta) > rem:
                return 1
            if depth == 0:
                self.fail(f"Could not certify Taylor enclosure on [{lo}, {hi}]")
            return (
                certify_taylor(lo, mid, cell_m3, depth - 1)
                + certify_taylor(mid, hi, cell_m3, depth - 1)
            )

        # Certify [0, 1] by direct Arb ball enclosure first, then [1, tail_start] by midpoint Taylor.
        def certify_ball_near_zero(lo, hi, depth=20):
            t_ball = fraction_to_arb(lo).union(fraction_to_arb(hi))
            enclosure = (
                asymptote_arb
                + cosine_arb * t_ball.cos()
                + sum(c * (r * t_ball).sinc() for r, c in terms)
            )
            if enclosure > 0:
                return 1
            if enclosure < 0:
                self.fail(f"Negative spectral enclosure on [{lo}, {hi}]")
            if depth == 0:
                self.fail(f"Could not certify ball enclosure near zero on [{lo}, {hi}]")
            mid = (lo + hi) / 2
            return (
                certify_ball_near_zero(lo, mid, depth - 1)
                + certify_ball_near_zero(mid, hi, depth - 1)
            )

        near_zero_cells = certify_ball_near_zero(Fraction(0), Fraction(1))
        self.assertGreaterEqual(near_zero_cells, 1)

        taylor_cells = 0
        for t in range(1, tail_start):
            taylor_cells += certify_taylor(Fraction(t), Fraction(t + 1), m3_bound(t))
        self.assertGreaterEqual(taylor_cells, tail_start - 1)

    def test_verify_cut_accepts_valid_boolean_and_rooted_cuts(self):
        boolean_cut = {
            "kind": "boolean",
            "points": [[0, 0, 0], [1, 0, 0], [0, 1, 0]],
            "data": [1, [1, -1, -1, 0, 1, 0]],
        }
        terms = verifier.verify_cut(boolean_cut)
        self.assertEqual(
            terms,
            [
                (Fraction(0), Fraction(1)),
                (Fraction(1), Fraction(-1)),
                (Fraction(1), Fraction(-1)),
                (Fraction(0), Fraction(0)),
                (Fraction(2), Fraction(1)),
                (Fraction(0), Fraction(0)),
            ],
        )

        # Unit-distance 4-cycle C_4 has independence number 2.
        c4_rooted = {
            "kind": "rooted",
            "points": [
                [0, 0, 0],
                [1, 0, 0],
                [1, 1, 0],
                [0, 1, 0],
                [Fraction(1, 2), Fraction(1, 2), 0],
            ],
            "data": [1, 2],
        }
        rooted_terms = verifier.verify_cut(c4_rooted)
        self.assertEqual(
            rooted_terms,
            [
                (Fraction(0), Fraction(2)),
                (Fraction(1, 2), Fraction(-1)),
                (Fraction(1, 2), Fraction(-1)),
                (Fraction(1, 2), Fraction(-1)),
                (Fraction(1, 2), Fraction(-1)),
            ],
        )

        # Regular tetrahedron scaled by 1/sqrt(2) has unit edges (K_4, alpha = 1).
        tetra_rooted = {
            "kind": "rooted",
            "points": [
                [0, 0, 0],
                [1, 1, 0],
                [1, 0, 1],
                [0, 1, 1],
                [Fraction(1, 2), Fraction(1, 2), Fraction(1, 2)],
            ],
            "data": [2, 1],
        }
        tetra_terms = verifier.verify_cut(tetra_rooted)
        self.assertEqual(tetra_terms[0], (Fraction(0), Fraction(1)))
        self.assertTrue(
            all(dist == Fraction(3, 8) and coef == -1 for dist, coef in tetra_terms[1:])
        )

    def test_verify_cut_rejects_invalid_inputs(self):
        bad_cases = [
            (
                {"kind": "boolean", "points": [[0, 0]], "data": [1, [1]]},
                "Expected points in three dimensions",
            ),
            (
                {"kind": "boolean", "points": [[0, 0, 0]], "data": [0, [1]]},
                "Squared scale must be positive",
            ),
            (
                {"kind": "boolean", "points": [[0, 0, 0]], "data": [-1, [1]]},
                "Squared scale must be positive",
            ),
            (
                {"kind": "boolean", "points": [[0, 0, 0], [1, 0, 0]], "data": [1, [1, 0]]},
                "Wrong number of Boolean coefficients",
            ),
            (
                {
                    "kind": "boolean",
                    "points": [[0, 0, 0], [1, 0, 0]],
                    "data": [1, [0, -1, 0]],
                },
                "Boolean inequality fails on an occupancy pattern",
            ),
            (
                {"kind": "unknown", "points": [[0, 0, 0]], "data": [1, 1]},
                "Expected a Boolean or rooted inequality",
            ),
            (
                {"kind": "rooted", "points": [], "data": [1, 0]},
                "Expected a Boolean or rooted inequality",
            ),
            (
                {
                    "kind": "rooted",
                    "points": [[0, 0, 0], [0, 0, 0], [1, 0, 0]],
                    "data": [1, 2],
                },
                "Rooted graph has repeated vertices",
            ),
            (
                {
                    "kind": "rooted",
                    "points": [
                        [0, 0, 0],
                        [1, 0, 0],
                        [1, 1, 0],
                        [0, 1, 0],
                        [Fraction(1, 2), Fraction(1, 2), 0],
                    ],
                    "data": [1, 1],
                },
                "Independence number exceeds the claimed bound",
            ),
        ]
        for cut, expected_message in bad_cases:
            with self.subTest(expected=expected_message):
                with self.assertRaisesRegex(ValueError, expected_message):
                    verifier.verify_cut(cut)

    def test_tamper_resistance_rejects_corrupted_certificates(self):
        legacy = load_certificate(LEGACY_CERT_PATH)
        deriv = load_certificate(DERIV_CERT_PATH)

        # 1. Dual objective above bound.
        over_bound = copy.deepcopy(deriv)
        over_bound["constant"] = "14844/100000"
        with self.assertRaisesRegex(ValueError, "Dual objective exceeds the requested bound"):
            verifier.verify(over_bound, DERIV_BOUND)

        # 2. Zero-frequency atom not majorized (H(0) < 1), via unit or cosine shift.
        low_unit = copy.deepcopy(legacy)
        low_unit["unit"] = str(Fraction(legacy["unit"]) - Fraction(1, 1000))
        with self.assertRaisesRegex(ValueError, "Spectral atom at zero is not majorized"):
            verifier.verify(low_unit, LEGACY_BOUND)

        low_cosine = copy.deepcopy(deriv)
        low_cosine["cosine"] = str(Fraction(deriv["cosine"]) - Fraction(1, 1000))
        with self.assertRaisesRegex(ValueError, "Spectral atom at zero is not majorized"):
            verifier.verify(low_cosine, DERIV_BOUND)

        # 3. Negative cut multiplier.
        neg_weight = copy.deepcopy(deriv)
        neg_weight["cuts"][0]["weight"] = "-1/1000"
        with self.assertRaisesRegex(ValueError, "Negative cut multiplier"):
            verifier.verify(neg_weight, DERIV_BOUND)

        # 4. Invalid Boolean inequality on occupancy pattern.
        bad_boolean = copy.deepcopy(legacy)
        bad_boolean["cuts"][0]["data"][1][0] = 0
        with self.assertRaisesRegex(ValueError, "Boolean inequality fails on an occupancy pattern"):
            verifier.verify(bad_boolean, LEGACY_BOUND)

        # 5. Cosine term not dominated by asymptote at infinity (z - |b| <= 0).
        bad_tail_cosine = copy.deepcopy(deriv)
        bad_tail_cosine["cosine"] = "1/100"
        with self.assertRaisesRegex(
            ValueError, "Constant term does not dominate the cosine at infinity"
        ):
            verifier.verify(bad_tail_cosine, DERIV_BOUND)

        # 6. Spectral negativity while preserving H(0) >= 1 and valid cuts.
        neg_spectrum = copy.deepcopy(legacy)
        shift = Fraction(1, 100)
        neg_spectrum["constant"] = str(Fraction(legacy["constant"]) - shift)
        neg_spectrum["unit"] = str(Fraction(legacy["unit"]) + shift)
        with self.assertRaisesRegex(
            ValueError, "Negative spectral value|does not dominate the cosine"
        ):
            verifier.verify(neg_spectrum, LEGACY_BOUND)

        # 7. Sign-flipped cosine breaks spectral nonnegativity while preserving H(0) >= 1 and z > |b|.
        flipped_cosine = copy.deepcopy(deriv)
        cos_val = Fraction(deriv["cosine"])
        flipped_cosine["cosine"] = str(-cos_val)
        flipped_cosine["unit"] = str(Fraction(deriv["unit"]) + 2 * cos_val)
        with self.assertRaisesRegex(ValueError, "Negative spectral value"):
            verifier.verify(flipped_cosine, DERIV_BOUND)

        # 8. Coordinate perturbation breaks spectral nonnegativity while preserving cut validity.
        bad_point = copy.deepcopy(legacy)
        bad_point["cuts"][2]["points"][0][0] = "0.25"
        with self.assertRaisesRegex(ValueError, "Negative spectral value"):
            verifier.verify(bad_point, LEGACY_BOUND)

        # 9. Non-positive asymptote at infinity.
        nonpos_asymptote = {
            "constant": "1/10",
            "unit": "1",
            "cuts": [
                {
                    "kind": "boolean",
                    "points": [[0, 0, 0]],
                    "data": [1, [1]],
                    "weight": "1/10",
                }
            ],
        }
        with self.assertRaisesRegex(
            ValueError, "Constant term does not dominate the cosine at infinity"
        ):
            verifier.verify(nonpos_asymptote, LEGACY_BOUND)

        # 10. CLI fails with exit code 1 on a tampered JSON file.
        with tempfile.TemporaryDirectory() as tmpdir:
            tampered_path = Path(tmpdir) / "tampered.json"
            tampered_path.write_text(json.dumps(bad_point))
            result = subprocess.run(
                [sys.executable, "-I", str(VERIFY_SCRIPT), str(tampered_path), "--bound", "0.148800"],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(result.returncode, 1)
            self.assertIn("Verification failed:", result.stderr)


if __name__ == "__main__":
    unittest.main()
