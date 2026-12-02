"""Explore upper bounds for the density of unit-distance-avoiding sets in R^3."""

import argparse
import itertools
import json
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.optimize import linprog, minimize


@dataclass
class Cut:
    kind: str
    points: list
    data: list
    terms: list

    def sampled(self, grid):
        radii, coefficients = np.array(self.terms).T
        return coefficients @ np.sinc(radii[:, None] * grid / np.pi)

    def values(self, autocorrelation):
        radii, coefficients = np.array(self.terms).T
        return coefficients @ autocorrelation(radii)


def boolean_cut(points, coefficients, divisor=1):
    """Use the quadratic inequality sum c_ij X_i X_j >= 0."""
    points_float = np.array(points, dtype=float)
    pairs = upper_pairs(len(points))
    terms = [
        (np.linalg.norm(points_float[i] - points_float[j]) / np.sqrt(divisor), c)
        for (i, j), c in zip(pairs, coefficients)
        if c
    ]
    return Cut("boolean", np.asarray(points).tolist(), [divisor, coefficients], terms)


@lru_cache
def upper_pairs(n):
    return tuple((i, j) for i in range(n) for j in range(i, n))


def read_published(path):
    cuts = []
    for line in Path(path).read_text().splitlines()[2:]:
        weight, kind, size, rhs, *data = line.split()
        size = int(size)
        if kind != "BQP" or int(rhs) != 0 or float(weight) > 0:
            raise ValueError("Expected homogeneous BQP inequalities from rn3.dat")
        pairs = upper_pairs(size)
        coefficients = [int(c) * (1 if i == j else 2)
                        for (i, j), c in zip(pairs, data)]
        points = np.array(data[len(pairs):], dtype=str).reshape(size, 3)
        for mask in range(1 << size):
            if sum(c for (i, j), c in zip(pairs, coefficients)
                   if mask & (1 << i) and mask & (1 << j)) < 0:
                raise ValueError("Invalid BQP inequality")
        cuts.append(boolean_cut(points, coefficients))
    return cuts


def solve(cuts, grid):
    objective = np.zeros(len(grid))
    objective[0] = -1
    equality = np.array([np.ones(len(grid)), np.sinc(grid / np.pi)])
    matrix = np.array([cut.sampled(grid) for cut in cuts]) if cuts else None
    result = linprog(objective, A_eq=equality, b_eq=[1, 0],
                     A_ub=-matrix if cuts else None,
                     b_ub=np.zeros(len(cuts)) if cuts else None, method="highs")
    if not result.success:
        raise RuntimeError(result.message)
    return result


def grid_autocorrelation(result, grid):
    active = result.x > 1e-11
    frequencies, weights = grid[active], result.x[active]

    def evaluate(radii):
        shape = np.shape(radii)
        values = np.sinc(np.asarray(radii).reshape(-1, 1) * frequencies / np.pi)
        return (values @ weights).reshape(shape)

    return evaluate


def baseline(grid):
    cuts = []
    for a, b, c in ((.3, .4, .4), (1.9, 1.9, 1.9), (2, 2, 2)):
        linear = -2 * (a + b + c + 1)
        constant = 3 * (a*a + b*b + c*c + 1) - 2 * (a*b + a*c + b*c + a + b + c)
        d = min(np.roots([3, linear, constant]))
        terms = [(0, 1)] + [(np.sqrt(s), -1) for s in (a, b, c, d)]
        cuts.append(Cut("published-tetrahedron", [], [a, b, c, float(d)], terms))
    centered = Cut("published-centered-tetrahedron", [], [], [(0, 1), (np.sqrt(3/8), -4)])
    for label, rows in (("sinc", []), ("centered tetrahedron", [centered]),
                        ("three translated tetrahedra", cuts)):
        print(f"{label}: {-solve(rows, grid).fun:.10f}", flush=True)


def three_point_cuts(autocorrelation):
    # Apart from upper/lower pair bounds, this is the homogeneous triple
    # constraint: X_0 + X_1 X_2 >= X_0 X_1 + X_0 X_2.
    steps = np.arange(1, 181)
    a = steps[:, None] / 100
    b = steps[None, :] / 100
    ab = autocorrelation(a) + autocorrelation(b) - 1
    values = autocorrelation(np.arange(361) / 100)
    candidates = []
    for i in range(len(steps)):
        for j in range(i, len(steps)):
            if i < 9:
                continue
            low, high = j - i, i + j + 2
            k = low + values[low:high + 1].argmin()
            violation = ab[i, j] - values[k]
            if violation > 1e-7:
                candidates.append((violation, i, j, k))
    cuts = [Cut("nonnegative", [[0, 0, 0], [i / 100, 0, 0]], [1, [0, 1, 0]],
                [(i / 100, 1)]) for i in range(1, 361) if values[i] < -1e-7]
    for _, i, j, k in sorted(candidates, reverse=True)[:32]:
        # Use a rational planar approximation to the triangle. The
        # polynomial is valid for every point placement.
        a, b, c = (i + 1) / 100, (j + 1) / 100, k / 100
        projection = np.clip((a*a + b*b - c*c)/(2*a), -b, b)
        points = [[0, 0, 0], [a, 0, 0],
                  [projection, np.sqrt(max(0, b*b - projection**2)), 0]]
        cuts.append(boolean_cut(np.around(points, 8), [1, -1, -1, 0, 1, 0]))
    return cuts


def independence(points, divisor):
    points = np.asarray(points, dtype=int)
    delta = points[:, None, :] - points[None, :, :]
    edges = (delta ** 2).sum(axis=-1) == divisor
    adjacency = [sum(1 << int(i) for i in np.flatnonzero(row)) for row in edges]

    @lru_cache(maxsize=None)
    def number(mask):
        if not mask:
            return 0
        bits = [i for i in range(len(points)) if mask & (1 << i)]
        v = max(bits, key=lambda i: (adjacency[i] & mask).bit_count())
        rest = mask ^ (1 << v)
        if not adjacency[v] & rest:
            return 1 + number(rest)
        return max(number(rest), 1 + number(rest & ~adjacency[v]))

    return number((1 << len(points)) - 1)


def lattice_clouds(rng, round_number):
    box = np.array(list(itertools.product(range(-4, 5), repeat=3)))
    for divisor in (1, 2, 3, 5, 6, 9, 10, 14):
        for count in (8, 12, 18, 24, 32, 40):
            for sample in range(4):
                center = (rng.uniform(-.5, .5, 3) if sample else np.zeros(3))
                stretch = rng.uniform(.68, 1.45, 3) if round_number or sample else 1
                ordered = np.argsort(((box-center)**2 * stretch).sum(axis=1), kind="stable")
                pool = box[ordered]
                if divisor % 2 == 0:
                    pool = pool[pool.sum(axis=1) % 2 == 0]
                if divisor == 3:
                    pool = pool[(pool[:, 0] - pool[:, 1]) % 2 == 0]
                    pool = pool[(pool[:, 0] - pool[:, 2]) % 2 == 0]
                yield pool[:count], divisor


def mine_rooted(autocorrelation, rng, round_number):
    candidates = []
    for points, divisor in lattice_clouds(rng, round_number):
        alpha = independence(points, divisor)
        radii = np.linalg.norm(points - points.mean(axis=0), axis=1)
        if np.count_nonzero(radii <= np.sqrt(divisor)) < 2:
            continue

        def objective(root):
            return -autocorrelation(np.linalg.norm(points - root, axis=1) / np.sqrt(divisor)).sum()

        root = points.mean(axis=0)
        starts = [root, root + rng.uniform(-1, 1, 3)]
        best_start = min(starts, key=objective)
        if objective(best_start) + alpha > .55:
            continue
        root = np.around(minimize(objective, best_start, method="BFGS",
                                  options={"maxiter": 40}).x, 8)
        violation = -objective(root) - alpha
        if violation > 1e-7:
            radii = np.linalg.norm(points - root, axis=1) / np.sqrt(divisor)
            cut = Cut("rooted", [*points.tolist(), root.tolist()], [divisor, alpha],
                      [(0, alpha), *((r, -1) for r in radii)])
            candidates.append((violation, cut))
    return sorted(candidates, key=lambda item: item[0], reverse=True)[:36]


def boolean_templates(seed):
    templates = {(len(cut.points), tuple(cut.data[1])) for cut in seed}
    # If S is an integer, S(S-1) >= 0. Here S has ±1 coefficients.
    for n in range(4, 9):
        for count in range(1, n):
            signs = [1] * count + [-1] * (n-count)
            coefficients = tuple((signs[i]**2-signs[i]) if i == j
                                 else 2*signs[i]*signs[j] for i, j in upper_pairs(n))
            templates.add((n, coefficients))
    return sorted(templates)


def mine_boolean(autocorrelation, seed, rng, starts_per_template):
    candidates = []
    for size, coefficients in boolean_templates(seed):
        pairs = upper_pairs(size)
        diagonal = sum(c for (i, j), c in zip(pairs, coefficients) if i == j)
        terms = [(i, j, c) for (i, j), c in zip(pairs, coefficients) if i != j and c]
        left, right, weights = np.array(terms).T

        def objective(flat):
            points = flat.reshape(size, 3)
            radii = np.linalg.norm(points[left] - points[right], axis=1)
            return diagonal + weights @ autocorrelation(radii)

        starts = [(rng.normal(size=(size, 3)) * rng.uniform(.15, .9)).ravel()
                  for _ in range(starts_per_template)]
        starts += [np.asarray(cut.points, dtype=float).ravel() for cut in seed
                   if cut.data[1] == list(coefficients)]
        for start in starts:
            result = minimize(objective, start, method="L-BFGS-B",
                              options={"maxiter": 80, "ftol": 1e-9})
            if result.fun < -1e-6:
                points = np.around(result.x.reshape(size, 3), 8)
                candidates.append((-result.fun, boolean_cut(points, list(coefficients))))
    return sorted(candidates, key=lambda item: item[0], reverse=True)[:48]


def dump_witness(path, cuts, result):
    # F(s) = z0 + z1 sinc(s) - sum y_k R_k(s), F(0) >= 1, F(s) >= 0.
    constant, unit = (-float(v) for v in result.eqlin.marginals)
    weights = -result.ineqlin.marginals
    payload = dict(constant=constant, unit=unit, cuts=[
        dict(kind=cut.kind, points=cut.points, data=cut.data, weight=float(weight))
        for cut, weight in zip(cuts, weights) if weight > 1e-10])
    if path is not None:
        Path(path).write_text(json.dumps(payload, indent=2) + "\n")
    return payload


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("published", type=Path)
    parser.add_argument("--output", default="trial-witness.json")
    parser.add_argument("--step", type=float, default=.02)
    parser.add_argument("--tmax", type=int, default=200)
    parser.add_argument("--rounds", type=int, default=2)
    parser.add_argument("--starts", type=int, default=12)
    args = parser.parse_args()
    grid = np.arange(0, args.tmax + args.step/2, args.step)
    grid = np.append(grid, 1e7)
    baseline(grid)
    seed = read_published(args.published)
    cuts = list(seed)
    result = solve(cuts, grid)
    print(f"published BQP constraints reoptimized: {-result.fun:.10f}", flush=True)

    for _ in range(4):
        more = three_point_cuts(grid_autocorrelation(result, grid))
        if not more:
            break
        cuts.extend(more)
        result = solve(cuts, grid)
    print(f"with three-point occupancy inequalities: {-result.fun:.10f}", flush=True)
    dump_witness(args.output, cuts, result)

    rng = np.random.default_rng(1743)
    stalls = 0
    for round_number in range(args.rounds):
        autocorrelation = grid_autocorrelation(result, grid)
        rooted = mine_rooted(autocorrelation, rng, round_number)
        boolean = mine_boolean(autocorrelation, seed, rng, args.starts)
        more = [cut for _, cut in [*rooted, *boolean]]
        previous = -result.fun
        cuts.extend(more)
        if more:
            result = solve(cuts, grid)
        print(f"round {round_number+1}: {-result.fun:.10f}, gain {previous + result.fun:.10f}, "
              f"{len(rooted)} violated graph cuts, {len(boolean)} violated BQP cuts", flush=True)
        dump_witness(args.output, cuts, result)
        stalls = stalls + 1 if -result.fun > .146 and previous + result.fun < .001 else 0
        if stalls >= 2:
            break


if __name__ == "__main__":
    main()
