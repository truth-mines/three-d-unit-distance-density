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
CERT_PATH = REPO_ROOT / "certificate.json"
SHA256SUMS_PATH = REPO_ROOT / "SHA256SUMS"
VERIFY_SCRIPT = REPO_ROOT / "verify.py"
EXPECTED_SHA256 = "1fff9ec465ae1012592039142c9406948cc046ec2c3ebaafbea2fd9c8f696249"
BOUND = Fraction(93, 625)


def load_certificate():
    return json.loads(CERT_PATH.read_text(), parse_float=Fraction)


def fraction_to_arb(value):
    value = Fraction(value)
    return arb(value.numerator) / arb(value.denominator)


class TestCertificateAndVerifier(unittest.TestCase):
    def setUp(self):
        ctx.prec = 128

    def test_certificate_checksum_matches_sha256sums(self):
        digest = hashlib.sha256(CERT_PATH.read_bytes()).hexdigest()
        self.assertEqual(digest, EXPECTED_SHA256)
        lines = [
            line.strip()
            for line in SHA256SUMS_PATH.read_text().splitlines()
            if line.strip()
        ]
        self.assertIn(f"{EXPECTED_SHA256}  certificate.json", lines)

    def test_cli_verifies_committed_certificate(self):
        result = subprocess.run(
            [sys.executable, "-I", str(VERIFY_SCRIPT), str(CERT_PATH), "--bound", "0.148800"],
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(result.returncode, 0, msg=result.stderr)
        self.assertIn(
            "Verified 11 cuts, 89 positive radii, 5570 intervals, and the tail from 1024",
            result.stdout,
        )
        self.assertIn("m_1(R^3) <= 93/625 <= 93/625", result.stdout)

    def test_cli_rejects_stricter_bound(self):
        result = subprocess.run(
            [sys.executable, "-I", str(VERIFY_SCRIPT), str(CERT_PATH), "--bound", "0.148799"],
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(result.returncode, 1)
        self.assertIn("Dual objective exceeds the requested bound", result.stderr)

    def test_independent_arb_ball_enclosure_crosscheck(self):
        """Independently verify certificate.json via direct Arb ball enclosures."""
        cert = load_certificate()
        constant = Fraction(cert["constant"])
        unit = Fraction(cert["unit"])
        self.assertEqual(constant, BOUND)
        self.assertEqual(len(cert["cuts"]), 11)

        coeffs = defaultdict(Fraction, {Fraction(0): constant, Fraction(1): unit})
        for cut in cert["cuts"]:
            weight = Fraction(cut["weight"])
            self.assertGreaterEqual(weight, 0)
            self.assertEqual(cut["kind"], "boolean")
            pts = [tuple(map(Fraction, p)) for p in cut["points"]]
            divisor, raw_coeffs = cut["data"]
            divisor = Fraction(divisor)
            self.assertGreater(divisor, 0)
            pairs = list(combinations_with_replacement(range(len(pts)), 2))
            cut_coeffs = list(map(Fraction, raw_coeffs))
            self.assertEqual(len(cut_coeffs), len(pairs))
            for mask in range(1 << len(pts)):
                total = sum(
                    c
                    for (i, j), c in zip(pairs, cut_coeffs)
                    if ((mask >> i) & 1) and ((mask >> j) & 1)
                )
                self.assertGreaterEqual(total, 0)
            for (i, j), c in zip(pairs, cut_coeffs):
                dist_sq = sum((x - y) ** 2 for x, y in zip(pts[i], pts[j])) / divisor
                coeffs[dist_sq] -= weight * c

        phi_zero = sum(coeffs.values())
        self.assertGreaterEqual(phi_zero, 1)
        asymptote = coeffs.pop(Fraction(0))
        self.assertGreater(asymptote, 0)

        terms = [
            (fraction_to_arb(d2).sqrt(), fraction_to_arb(c))
            for d2, c in sorted(coeffs.items())
            if c != 0
        ]
        self.assertEqual(len(terms), 89)

        asymptote_arb = fraction_to_arb(asymptote)
        tail_mass = sum((abs(c) / r for r, c in terms), arb(0))
        tail_start = 1024
        self.assertTrue(asymptote_arb * tail_start > tail_mass)

        def certify_ball(lo, hi, depth=20):
            t_ball = fraction_to_arb(lo).union(fraction_to_arb(hi))
            enclosure = asymptote_arb + sum(
                c * (r * t_ball).sinc() for r, c in terms
            )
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
        base = load_certificate()

        # 1. Dual objective above bound.
        over_bound = copy.deepcopy(base)
        over_bound["constant"] = "94/625"
        with self.assertRaisesRegex(ValueError, "Dual objective exceeds the requested bound"):
            verifier.verify(over_bound, BOUND)

        # 2. Zero-frequency atom not majorized (Phi(0) < 1).
        low_unit = copy.deepcopy(base)
        low_unit["unit"] = str(Fraction(base["unit"]) - Fraction(1, 1000))
        with self.assertRaisesRegex(ValueError, "Spectral atom at zero is not majorized"):
            verifier.verify(low_unit, BOUND)

        # 3. Negative cut multiplier.
        neg_weight = copy.deepcopy(base)
        neg_weight["cuts"][0]["weight"] = "-1/1000"
        with self.assertRaisesRegex(ValueError, "Negative cut multiplier"):
            verifier.verify(neg_weight, BOUND)

        # 4. Invalid Boolean inequality on occupancy pattern.
        bad_boolean = copy.deepcopy(base)
        bad_boolean["cuts"][0]["data"][1][0] = 0
        with self.assertRaisesRegex(ValueError, "Boolean inequality fails on an occupancy pattern"):
            verifier.verify(bad_boolean, BOUND)

        # 5. Spectral negativity while preserving Phi(0) >= 1 and valid cuts.
        neg_spectrum = copy.deepcopy(base)
        shift = Fraction(1, 100)
        neg_spectrum["constant"] = str(Fraction(base["constant"]) - shift)
        neg_spectrum["unit"] = str(Fraction(base["unit"]) + shift)
        with self.assertRaisesRegex(ValueError, "Negative spectral value|positive limit"):
            verifier.verify(neg_spectrum, BOUND)

        # 6. Coordinate perturbation breaks spectral nonnegativity while preserving cut validity.
        bad_point = copy.deepcopy(base)
        bad_point["cuts"][2]["points"][0][0] = "0.25"
        with self.assertRaisesRegex(ValueError, "Negative spectral value"):
            verifier.verify(bad_point, BOUND)

        # 7. Non-positive asymptote at infinity.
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
        with self.assertRaisesRegex(ValueError, "positive limit at infinity"):
            verifier.verify(nonpos_asymptote, BOUND)

        # 8. CLI fails with exit code 1 on a tampered JSON file.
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
