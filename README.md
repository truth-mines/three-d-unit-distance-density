# Upper bound for unit-distance-avoiding sets in three dimensions

Let $m_1(\mathbb{R}^3)$ be the supremum of centered-cube upper densities of Lebesgue-measurable subsets of $\mathbb{R}^3$ containing no pair of points at Euclidean distance $1$. This repository provides a rational dual certificate and a rigorous verifier proving

$$m_1(\mathbb{R}^3) \le \frac{93}{625} = 0.148800.$$

The bound improves the published bound $0.1532996$ of DeCorte, de Oliveira Filho, and Vallentin (2022, Table 2) by $0.0044996$ and Sergi Galán's 2026 bound $0.15158538$ by $0.00278538$, while remaining above the tighter earlier bound $m_1(\mathbb{R}^3) \le 0.1484526$ reported by Carson Crocker (2026-11-02, [doi:10.5281/zenodo.23887544](https://doi.org/10.5281/zenodo.23887544), concept [doi:10.5281/zenodo.23633553](https://doi.org/10.5281/zenodo.23633553)). It implies that the measurable fractional chromatic number of $\mathbb{R}^3$ is at least $625/93 > 6.72043$. The threshold $m_1(\mathbb{R}^3) < 1/7 \approx 0.142857$ (which would raise the measurable chromatic number lower bound from $7$ to $8$) and the question $\chi(\mathbb{R}^3) \ge 8$ remain open.

## Verification scope and trust base

This repository provides a **computer-verified exact rational and Arb ball-arithmetic certificate proof**. It is **not** formalized in Lean or another proof assistant.

The proof rests on three audited components:

1. **Pinned rational certificate (`certificate.json`, `SHA256SUMS`).** The JSON file stores the rational dual objective $B = 93/625$, the unit-distance multiplier $a = 1216281530023/10^{12}$, and 11 Boolean quadric inequalities with rational point coordinates and nonnegative rational multipliers. Its SHA-256 digest `1fff9ec465ae1012592039142c9406948cc046ec2c3ebaafbea2fd9c8f696249` is pinned in `SHA256SUMS`.
2. **Primary verifier (`verify.py`).** Using only Python 3 standard-library exact rationals (`fractions.Fraction`) and [python-flint 0.9.0](https://pypi.org/project/python-flint/0.9.0/) (Arb midpoint-radius ball arithmetic at 128-bit working precision), `verify.py` checks every Boolean inequality on all $2^n$ zero-one occupancy patterns and combines equal squared radii in exact rational arithmetic into 89 distinct positive radii. It then verifies $\Phi(0) = 1000001399563/10^{12} \ge 1$ and asymptote $c_0 = 429164009/62500000000 > 0$, certifies $\Phi(t) \ge 0$ on $[0, 1024]$ across 5,570 intervals using Arb endpoint bounds and a uniform second-derivative margin, and certifies the tail $t \ge 1024$ via $|\Omega(rt)| \le 1/(rt)$.
3. **Independent interval-ball cross-check and tamper suite (`test_verify.py`).** Independently of `verify.py`, `test_verify.py` parses `certificate.json`, rechecks all 11 Boolean inequalities and exact rational reductions, and certifies $\Phi(t) > 0$ on $[0, 1024]$ by direct Arb ball evaluation on `arb.union` interval enclosures without using the linear-interpolant curvature bound. It also tests CLI behavior, rooted-graph verification logic, and rejection of tampered certificates violating the objective bound, zero-frequency majorization, cut weight nonnegativity, Boolean occupancy nonnegativity, spectral nonnegativity, or positive asymptote.

An independent pre-publication audit rederived the density reduction and checked the same certificate with a separate verifier using second-order Taylor enclosures and a rational tail bound. Both the Arb and `mpmath.iv` interval backends passed. The audit also confirmed that modified certificates violating the Boolean, zero-frequency, or spectral inequalities are rejected.

## Mathematical proof

Let $A \subseteq \mathbb{R}^3$ be a Lebesgue-measurable set avoiding distance $1$. To bound the centered-cube upper density of $A$, it suffices to bound the density $\delta > 0$ of a periodic measurable unit-distance-avoiding set. Intersect $A$ with a centered cube of side $L$ and repeat that piece periodically with period $L + 2$ along all three coordinate axes. Distinct periodic copies have a gap of at least $2$, so the periodic union still avoids distance $1$. As $L \to \infty$ along a sequence of cubes approaching the upper density of $A$, the volume loss factor $(L/(L+2))^3$ tends to $1$.

Let $g = 1_A$ on the period torus with normalized volume. Average the autocorrelation of $g$ over all directions of a displacement vector $h$ of length $r$, and divide by $\delta$ to define $F(r)$. By Plancherel's theorem,

$$F(r) = \int_{[0,\infty)} \Omega(rt)\,d\mu(t), \qquad \Omega(x) = \begin{cases} \sin(x)/x & x \ne 0, \\ 1 & x = 0. \end{cases}$$

Here $\mu$ is the nonnegative radial spectral measure whose frequency shell at radius $t$ carries mass $\sum_{\|\xi\| = t} |\widehat{g}(\xi)|^2 / \delta$ with Fourier frequencies in radians. Averaging $e^{i\xi \cdot h}$ over the sphere $\|h\| = r$ gives $\Omega(rt)$. The total mass is $\mu([0,\infty)) = F(0) = 1$, the zero-frequency atom has mass $\mu(\{0\}) = \delta$, and avoiding distance $1$ forces $F(1) = 0$.

Now consider a finite configuration of points $p_0, \dots, p_{n-1} \in \mathbb{R}^3$ and upper-triangular rational coefficients $c_{ij}$ ($0 \le i \le j < n$) satisfying

$$\sum_{0 \le i \le j < n} c_{ij} X_i X_j \ge 0 \qquad \text{for all } X \in \{0, 1\}^n.$$

Translate the configuration uniformly over the period torus, rotate it uniformly over $O(3)$, and let $X_i$ be the indicator that the image of $p_i$ lands in $A$. Averaging the pointwise inequality and dividing by $\delta$ gives $\sum_{i \le j} c_{ij} F(r_{ij}) \ge 0$, where $r_{ij} = \|p_i - p_j\|$. Replacing each $F(r)$ with $\Omega(rt)$ defines the spectral expression $R_j(t)$ for the $j$-th cut, so $\int_{[0,\infty)} R_j(t)\,d\mu(t) \ge 0$. For example, the three-point cut uses $X_0 - X_0 X_1 - X_0 X_2 + X_1 X_2 \ge 0$. The verifier also supports rooted graph inequalities $X_0(\alpha - \sum_i X_i) \ge 0$ where $\alpha$ bounds the independence number of the unit-distance graph on the non-root points, although no rooted graph cut appears in `certificate.json`.

Given a dual constant $B > 0$, a unit-distance multiplier $a \in \mathbb{Q}$, and nonnegative rational weights $y_j \ge 0$, define

$$\Phi(t) = B + a\Omega(t) - \sum_j y_j R_j(t) = c_0 + \sum_{k=1}^{m} b_k \Omega(r_k t),$$

where equal squared radii $r_k^2 > 0$ are combined in exact rational arithmetic and $c_0 = \lim_{t \to \infty} \Phi(t)$. If $\Phi(0) \ge 1$ and $\Phi(t) \ge 0$ for every $t \ge 0$, then integrating against $\mu$ gives

$$\delta = \mu(\{0\}) \le \int_{[0,\infty)} \Phi(t)\,d\mu(t) = B + a F(1) - \sum_j y_j \int_{[0,\infty)} R_j(t)\,d\mu(t) \le B.$$

To certify $\Phi(t) \ge 0$ on all of $[0, \infty)$ rigorously:

- **Finite range $[0, T]$.** Since $\Omega(rt) = \int_0^1 \cos(rtu)\,du$, each term $b_k \Omega(r_k t)$ satisfies $|(b_k \Omega(r_k t))''| \le |b_k| r_k^2 / 3$. Setting $M = \sum_{k=1}^{m} |b_k| r_k^2 / 3$, the linear interpolant of $\Phi$ on an interval $[t_0, t_1]$ of width $h = t_1 - t_0$ differs from $\Phi$ by at most $M h^2 / 8$. Whenever Arb certifies $\Phi(t_0) > M h^2 / 8$ and $\Phi(t_1) > M h^2 / 8$, we have $\Phi(t) > 0$ on $[t_0, t_1]$. Otherwise `verify.py` bisects $[t_0, t_1]$ recursively.
- **Tail $[T, \infty)$.** For every $r > 0$ and $t \ge T$, $|\Omega(rt)| = |\sin(rt)| / (rt) \le 1 / (rt)$. Therefore $c_0 T > \sum_{k=1}^{m} |b_k| / r_k$ implies $\Phi(t) > 0$ for all $t \ge T$.

## Certificate summary

Each cut in `certificate.json` stores `kind`, a list `points` of rational three-dimensional coordinates, `data = [divisor, coefficients]` where coordinates are scaled by $1 / \sqrt{\text{divisor}}$ and upper-triangular Boolean coefficients are ordered lexicographically by $(i, j)$ including the diagonal, and a nonnegative rational `weight`.

| Quantity | Exact or certified value |
| :--- | :--- |
| Dual bound $B$ | $93/625 = 0.148800$ |
| Measurable fractional chromatic bound $1/B$ | $625/93 \approx 6.720430$ |
| Unit-distance multiplier $a$ | $1216281530023 / 10^{12}$ |
| Zero-frequency value $\Phi(0)$ | $1000001399563 / 10^{12} \ge 1$ |
| Asymptote $c_0 = \lim_{t \to \infty} \Phi(t)$ | $429164009 / 62500000000 \approx 0.006867$ |
| Boolean quadric cuts | 11 (2 on 3 active points, 2 on 4 active points in 6-point templates, 7 on 5 active points) |
| Distinct positive radii | 89 (spanning $r \approx 0.008808$ to $r \approx 1.000412$) |
| Certified intervals on $[0, 1024]$ | 5,570 (with curvature bound $M \approx 0.669566$) |
| Tail start $T$ | $1024$ (with $c_0 T \approx 7.031423 > 5.205106 \approx \sum |b_k|/r_k$) |

## Running all checks

Install Python 3.12 (or 3.10+) and pinned `python-flint==0.9.0`, then run the checksum check, the primary verifier, and the test suite. All checks finish in under 10 seconds.

```sh
python3 -m pip install python-flint==0.9.0
sha256sum -c SHA256SUMS
python3 -I verify.py certificate.json --bound 0.148800
python3 -B -m unittest -v test_verify.py
```

The primary verifier prints:

```text
Verified 11 cuts, 89 positive radii, 5570 intervals, and the tail from 1024
m_1(R^3) <= 93/625 <= 93/625
```

## Optional search reproduction

The search scripts `search.py` and `polish.py` are discovery tools and are not part of the proof trust base. The finite-grid linear program maximizes the zero-frequency mass under frequency nonnegativity, normalization, $F(1) = 0$, and candidate cuts. The search starts from the seven finite Boolean inequalities in `rn3.dat` from DeCorte, de Oliveira Filho, and Vallentin, adds violated three-point inequalities, and mines Boolean templates together with 192 sampled lattice configurations of up to 40 vertices. No violated rooted lattice cut appeared in these samples, so all new cuts came from Boolean templates. The table below records the finite-grid progression:

| Constraints or round | Finite-grid objective | Gain in mining round |
| :--- | ---: | ---: |
| Sinc alone | 0.1784618426 | |
| Centered tetrahedron | 0.1754229149 | |
| Three translated tetrahedra | 0.1656071776 | |
| Reoptimized published Boolean constraints | 0.1532592188 | |
| Add three-point constraints | 0.1530174570 | |
| First mining round | 0.1497410195 | 0.0032764375 |
| Second mining round | 0.1489151321 | 0.0008258874 |
| Third mining round | 0.1487291424 | 0.0001859897 |

Reoptimizing the active cuts from the final round on a wider, finer grid gave $0.1487986004$, and rounding the dual multipliers and padding the constant yielded the verified bound $93/625 = 0.148800$.

To rerun the search, install NumPy and SciPy, extract `anc/rn3.dat` from the [source archive of arXiv:1804.09099v4](https://arxiv.org/src/1804.09099v4) (SHA-256 `0d884b0a70bfa1d887673e4de30e22cf5d869a4466e1e1d32d0e22a0724d5783`), and run:

```sh
OPENBLAS_NUM_THREADS=1 python3 -B search.py anc/rn3.dat --rounds 9 --output trial-witness.json
OPENBLAS_NUM_THREADS=1 python3 -B polish.py trial-witness.json reproduced.json --padding 0.000001
python3 -I verify.py reproduced.json --bound 0.148800
```

The end-to-end replay used Python 3.12.3, NumPy 1.26.4, and SciPy 1.11.4. Floating-point and solver tie-breaking differences can change regenerated cuts and multipliers, so always check any regenerated output with `verify.py`. The committed `certificate.json` is the fixed input for the proof.

## Repository layout

- `certificate.json`: rational dual certificate proving $m_1(\mathbb{R}^3) \le 93/625 = 0.148800$.
- `SHA256SUMS`: SHA-256 checksum for `certificate.json`.
- `verify.py`: standalone exact-rational and Arb ball-arithmetic verifier.
- `test_verify.py`: unit, independent Arb ball-enclosure cross-check, CLI, and tamper-resistance tests.
- `search.py`: optional floating-point cutting-plane search script (requires NumPy and SciPy).
- `polish.py`: optional fine-grid reoptimization and dual rounding script (requires NumPy and SciPy).
- `.github/workflows/verify.yml`: continuous integration installing pinned `python-flint==0.9.0` and running all checksum, verification, and test commands.
- `.zenodo.json`, `CITATION.cff`, `LICENSE`: archival and citation metadata under the MIT License.

## References

- Gergely Ambrus, Adrián Csiszárik, Máté Matolcsi, Dániel Varga, and Pál Zsámboki, *The density of planar sets avoiding unit distances*, Mathematical Programming 207 (2024), 303-327. [DOI: 10.1007/s10107-023-02012-9](https://doi.org/10.1007/s10107-023-02012-9), [arXiv:2207.14179](https://arxiv.org/abs/2207.14179).
- Evan DeCorte, Fernando Mário de Oliveira Filho, and Frank Vallentin, *Complete positivity and distance-avoiding sets*, Mathematical Programming 191 (2022), 487-558. [DOI: 10.1007/s10107-020-01562-6](https://doi.org/10.1007/s10107-020-01562-6), [arXiv:1804.09099](https://arxiv.org/abs/1804.09099).
- Sergi Galán, *The density of sets in three-space avoiding the distance 1* (2026), three-dimensional certificate `m1r3` proving $m_1(\mathbb{R}^3) \le 0.15158538$ at revision `cb660f322dce47a773f347d39818ffc46e6ca72c`. [GitHub repository](https://github.com/decalion89/chromatic-number-of-the-plane/tree/cb660f322dce47a773f347d39818ffc46e6ca72c/data/forbidden_distances/m1r3).
- Fredrik Johansson, *Arb: Efficient arbitrary-precision midpoint-radius interval arithmetic*, IEEE Transactions on Computers 66 (2017), 1281-1292. [DOI: 10.1109/TC.2017.2690633](https://doi.org/10.1109/TC.2017.2690633).
- Fernando Mário de Oliveira Filho and Frank Vallentin, *Fourier analysis, linear programming, and densities of distance avoiding sets in $\mathbb{R}^n$*, Journal of the European Mathematical Society 12 (2010), 1417-1428. [DOI: 10.4171/jems/236](https://doi.org/10.4171/jems/236), [arXiv:0808.1822](https://arxiv.org/abs/0808.1822).

## License

MIT License. See [LICENSE](LICENSE).
