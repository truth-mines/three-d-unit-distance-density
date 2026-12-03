"""Check a rational radial Fourier dual certificate using exact arithmetic and Arb."""

import argparse
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path

from flint import arb, ctx


def squared_distance(a, b, divisor):
    return sum((x - y) ** 2 for x, y in zip(a, b)) / divisor


def verify_cut(cut):
    points = [tuple(map(Fraction, point)) for point in cut["points"]]
    if any(len(point) != 3 for point in points):
        raise ValueError("Expected points in three dimensions")
    divisor, data = cut["data"]
    divisor = Fraction(divisor)
    if divisor <= 0:
        raise ValueError("Squared scale must be positive")
    kind = cut["kind"]
    if kind in ("boolean", "nonnegative"):
        pairs = list(combinations_with_replacement(range(len(points)), 2))
        coefficients = list(map(Fraction, data))
        if len(coefficients) != len(pairs):
            raise ValueError("Wrong number of Boolean coefficients")
        for mask in range(1 << len(points)):
            if sum(c for (i, j), c in zip(pairs, coefficients)
                   if (mask >> i) & (mask >> j) & 1) < 0:
                raise ValueError("Boolean inequality fails on an occupancy pattern")
        return [(squared_distance(points[i], points[j], divisor), c)
                for (i, j), c in zip(pairs, coefficients)]

    if kind != "rooted" or not points:
        raise ValueError("Expected a Boolean or rooted inequality")
    sites, root = points[:-1], points[-1]
    if len(set(sites)) != len(sites):
        raise ValueError("Rooted graph has repeated vertices")
    neighbors = [0] * len(sites)
    for i, j in combinations(range(len(sites)), 2):
        if squared_distance(sites[i], sites[j], divisor) == 1:
            neighbors[i] |= 1 << j
            neighbors[j] |= 1 << i

    @lru_cache(maxsize=None)
    def independent_number(mask):
        if mask == 0:
            return 0
        first = mask & -mask
        vertex = first.bit_length() - 1
        rest = mask ^ first
        with_vertex = 1 + independent_number(rest & ~neighbors[vertex])
        return max(with_vertex, independent_number(rest)) if rest & neighbors[vertex] else with_vertex

    alpha = Fraction(data)
    if alpha < independent_number((1 << len(sites)) - 1):
        raise ValueError("Independence number exceeds the claimed bound")
    return [(Fraction(0), alpha)] + [
        (squared_distance(site, root, divisor), Fraction(-1)) for site in sites
    ]


def cast(q):
    q = Fraction(q)
    return arb(q.numerator) / arb(q.denominator)


def verify(certificate, bound):
    constant = Fraction(certificate["constant"])
    if not 0 < constant <= bound:
        raise ValueError("Dual objective exceeds the requested bound")
    cosine_coefficient = Fraction(certificate.get("cosine", 0))
    coefficients = defaultdict(Fraction, {Fraction(0): constant,
                                         Fraction(1): Fraction(certificate["unit"])})
    for cut in certificate["cuts"]:
        weight = Fraction(cut["weight"])
        if weight < 0:
            raise ValueError("Negative cut multiplier")
        for distance, coefficient in verify_cut(cut):
            coefficients[distance] -= weight * coefficient
    at_zero = cosine_coefficient + sum(coefficients.values())
    if at_zero < 1:
        raise ValueError("Spectral atom at zero is not majorized")
    asymptote = coefficients.pop(Fraction(0))
    tail_floor = asymptote - abs(cosine_coefficient)
    if tail_floor <= 0:
        raise ValueError("Constant term does not dominate the cosine at infinity")
    offset, cosine, floor = map(cast, (asymptote, cosine_coefficient, tail_floor))
    terms = [(cast(distance).sqrt(), cast(coefficient)) for distance, coefficient in
             sorted(coefficients.items()) if coefficient]

    # The sinc integral gives a uniform bound on the second derivative.
    cosine_curvature = abs(cosine)
    curvature = cosine_curvature + cast(sum(abs(c) * r2 for r2, c in coefficients.items()) / 3)
    tail_mass = sum((abs(coefficient) / radius for radius, coefficient in terms), arb(0))
    tail_start = 1
    while not floor * tail_start > tail_mass:
        tail_start *= 2

    # For t > 0, differentiating sin(rt)/(rt) gives a decaying curvature bound.
    first = sum((abs(coefficient) * radius for radius, coefficient in terms), arb(0))
    second = cast(2 * sum(abs(c) for c in coefficients.values()))
    third = 2 * tail_mass

    @lru_cache(maxsize=32768)
    def value(t):
        if not t:
            return cast(at_zero)
        freq = cast(t)
        return offset + cosine * freq.cos() + sum(coefficient * (radius * freq).sinc()
                                    for radius, coefficient in terms)

    def verify_interval(lo, hi, depth, cell_curvature):
        margin = cell_curvature * cast((hi - lo) ** 2 / 8)
        left, right = value(lo), value(hi)
        if left > margin and right > margin:
            return 1
        if left < 0 or right < 0:
            raise ValueError(f"Negative spectral value in [{lo}, {hi}]")
        if depth == 0:
            raise ValueError(f"Could not certify [{lo}, {hi}]")
        mid = (lo + hi) / 2
        return (verify_interval(lo, mid, depth - 1, cell_curvature)
                + verify_interval(mid, hi, depth - 1, cell_curvature))

    intervals = 0
    for t in range(tail_start):
        cell_curvature = curvature
        if t:
            decaying = cosine_curvature + (first + (second + third / t) / t) / t
            if decaying < curvature:
                cell_curvature = decaying
        intervals += verify_interval(Fraction(t), Fraction(t + 1), 20, cell_curvature)
    print(f"Verified {len(certificate['cuts'])} cuts, {len(terms)} positive radii, "
          f"{intervals} intervals, and the tail from {tail_start}")
    print(f"m_1(R^3) <= {constant} <= {bound}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("certificate", type=Path)
    parser.add_argument("--bound", type=Fraction, required=True)
    args = parser.parse_args()
    ctx.prec = 128
    try:
        certificate = json.loads(args.certificate.read_text(), parse_float=Fraction)
        verify(certificate, args.bound)
    except (KeyError, TypeError, ValueError) as error:
        parser.exit(1, f"Verification failed: {error}\n")


if __name__ == "__main__":
    main()
