"""Reoptimize the selected cuts on a wider frequency grid and round the dual."""

import argparse
from fractions import Fraction
import json
from pathlib import Path

import numpy as np

from search import Cut, boolean_cut, dump_witness, solve


def rebuild(cut):
    points = cut["points"]
    divisor, data = cut["data"]
    if cut["kind"] in ("boolean", "nonnegative"):
        return boolean_cut(points, data, divisor)
    if cut["kind"] != "rooted":
        raise ValueError("Unrecognized cut")
    radii = np.linalg.norm(np.array(points[:-1]) - points[-1], axis=1) / np.sqrt(divisor)
    return Cut("rooted", points, [divisor, data], [(0, data), *((r, -1) for r in radii)])


def round_dual(payload, padding):
    def round_coefficient(value):
        denominator = 10**12
        return str(Fraction(round(Fraction(str(value)) * denominator), denominator))

    objective = Fraction(str(payload["constant"])) + padding
    payload["constant"] = str(Fraction(-((-objective * 10**6) // 1), 10**6))
    payload["unit"] = round_coefficient(payload["unit"])
    for cut in payload["cuts"]:
        cut["weight"] = round_coefficient(cut["weight"])
        cut["points"] = [[str(v) for v in point] for point in cut["points"]]
    return payload


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("trial", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--padding", type=Fraction, default=Fraction(1, 100000))
    args = parser.parse_args()
    cuts = [rebuild(cut) for cut in json.loads(args.trial.read_text())["cuts"]]
    grid = np.concatenate([np.arange(0, 200, .005), np.arange(200, 1800, .05), [1e8]])
    result = solve(cuts, grid)
    print(f"Reoptimized value: {-result.fun:.10f}")
    payload = round_dual(dump_witness(None, cuts, result), args.padding)
    args.output.write_text(json.dumps(payload, indent=2) + "\n")
    print(f"Rounded objective: {payload['constant']}")


if __name__ == "__main__":
    main()
