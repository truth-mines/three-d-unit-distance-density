# Upper bound for unit-distance-avoiding sets in three dimensions

Let $m_1(\mathbb{R}^3)$ be the supremum of centered-cube upper densities of Lebesgue-measurable subsets of $\mathbb{R}^3$ containing no pair of points at Euclidean distance $1$. This repository provides a rational dual certificate and a rigorous verifier proving

$$m_1(\mathbb{R}^3) \le \frac{14843}{100000} = 0.148430.$$

The primary certificate (`derivative-certificate.json`) combines Davies's radial derivative identity ([arXiv:2610.12301](https://arxiv.org/abs/2610.12301), Theorem 8.1) with 112 Boolean quadric inequalities on three- and five-point rational configurations. It improves Carson Crocker's November 2, 2026 bound $74226299721/500000000000 = 0.148452599442$ ([doi:10.5281/zenodo.23887544](https://doi.org/10.5281/zenodo.23887544), concept [doi:10.5281/zenodo.23633553](https://doi.org/10.5281/zenodo.23633553)) by $11299721/500000000000 = 0.000022599442$, King Tat Wong's November 5, 2026 bound $0.149564$ ([doi:10.5281/zenodo.23972923](https://doi.org/10.5281/zenodo.23972923)), Sergi Galán's 2026 bound $0.15158538$, and the published bound $0.1532996$ of DeCorte, de Oliveira Filho, and Vallentin (2022, Table 2). It implies that the measurable fractional chromatic number of $\mathbb{R}^3$ is at least $100000/14843 > 6.73718$. The threshold $m_1(\mathbb{R}^3) < 1/7 \approx 0.142857$ (which would raise the measurable chromatic number lower bound from $7$ to $8$) remains open.

The repository also retains the earlier sinc-only certificate (`certificate.json`), proving $m_1(\mathbb{R}^3) \le 93/625 = 0.148800$ without the radial derivative equality, so earlier references remain reproducible.

## Verification scope and trust base

This repository provides a computer-verified exact rational and Arb ball-arithmetic certificate proof. It is not formalized in Lean or another proof assistant.

The proof rests on three audited components:

1. Pinned rational certificates (`derivative-certificate.json`, `certificate.json`, `SHA256SUMS`). Each JSON file stores the rational dual objective $B$, the unit-distance multiplier $a$, an optional radial-derivative cosine multiplier $b$ (nonzero in `derivative-certificate.json` and omitted in `certificate.json`), and Boolean quadric inequalities with rational point coordinates and nonnegative rational multipliers. Both SHA-256 digests are pinned in `SHA256SUMS`.
2. Primary verifier (`verify.py`). Using only Python 3 standard-library exact rationals (`fractions.Fraction`) and [python-flint 0.9.0](https://pypi.org/project/python-flint/0.9.0/) (Arb midpoint-radius ball arithmetic at 128-bit working precision), `verify.py` checks every Boolean inequality on all $2^n$ zero-one occupancy patterns and combines equal squared radii in exact rational arithmetic. For `derivative-certificate.json`, it verifies $H(0) = 312500238757/312500000000 \ge 1$ and tail floor $z - |b| = 330448547/10^{12} > 0$, certifies $H(t) \ge 0$ on $[0, 32768]$ across 34,757 intervals using Arb endpoint bounds and global or decaying second-derivative margins, and certifies the tail $t \ge 32768$ via $|\Omega(rt)| \le 1/(rt)$. On `certificate.json`, the same verifier certifies 11 cuts and 89 positive radii across 1,259 intervals on $[0, 1024]$ and the tail from $1024$.
3. Independent cross-check and tamper suite (`test_verify.py`). Independently of `verify.py`, `test_verify.py` parses both certificates, rechecks every Boolean inequality and exact rational reduction, certifies `derivative-certificate.json` on $[0, 1]$ by direct Arb ball enclosures and on $[1, 32768]$ by midpoint quadratic Taylor bounds computed from `sin` and `cos` directly (without `arb.sinc`), and certifies `certificate.json` on $[0, 1024]$ by direct Arb ball enclosures. It also tests CLI behavior, rooted-graph verification logic, and rejection of tampered certificates violating the objective bound, zero-frequency majorization, cut weight nonnegativity, Boolean occupancy nonnegativity, cosine tail dominance, or spectral nonnegativity.

## Mathematical proof

Let $A \subseteq \mathbb{R}^3$ be a Lebesgue-measurable set avoiding distance $1$. Take a compact subset $K$ of the intersection of $A$ with a centered cube of side $L$. Inner regularity allows arbitrarily small volume loss. Repeat $K$ with period $L + 2$ along all three coordinate axes to obtain a periodic measurable set $A'$ of density $\delta > 0$. Distinct copies are separated by at least $2$, so $A'$ avoids distance $1$. Because the distance set of $K$ is compact and omits $1$, there exists an open interval around $1$ containing no Euclidean distance between two points of $A'$. As $L \to \infty$ along centered cubes approaching the upper density of $A$, the periodization factor $(L/(L+2))^3$ tends to $1$, so it suffices to bound $\delta$.

Let $g = 1_{A'}$ on the period torus with normalized volume. Average the autocorrelation of $g$ over all directions of a displacement vector $h$ of length $r$, and divide by $\delta$ to define $F(r)$. By Plancherel's theorem,

$$F(r) = \int_{[0,\infty)} \Omega(rt)\,d\mu(t), \qquad \Omega(x) = \begin{cases} \sin(x)/x & x \ne 0, \\ 1 & x = 0. \end{cases}$$

Here $\mu$ is the nonnegative radial spectral measure whose frequency shell at radius $t$ carries mass $\sum_{\|\xi\| = t} |\widehat{g}(\xi)|^2 / \delta$ with Fourier frequencies in radians. Averaging $e^{i\xi \cdot h}$ over the sphere $\|h\| = r$ gives $\Omega(rt)$. The total mass is $\mu([0,\infty)) = F(0) = 1$, and the zero-frequency atom has mass $\mu(\{0\}) = \delta$.

Because $A'$ avoids an open interval around distance $1$, both $F(1) = 0$ and $F'(1) = 0$. For $r > 0$,

$$r\,\frac{d}{dr}\Omega(rt) = \cos(rt) - \Omega(rt).$$

After division by $r$, this derivative is uniformly bounded in $t$ on every compact subset of $(0, \infty)$. Since $\mu$ is a finite measure, dominated convergence permits differentiation under the integral at $r = 1$ and yields Davies's three-dimensional radial derivative equality ([arXiv:2610.12301](https://arxiv.org/abs/2610.12301), Theorem 8.1):

$$\int_{[0,\infty)} \Omega(t)\,d\mu(t) = 0, \qquad \int_{[0,\infty)} \cos(t)\,d\mu(t) = 0.$$

Now consider a finite configuration of points $p_0, \dots, p_{n-1} \in \mathbb{R}^3$ and upper-triangular rational coefficients $c_{ik}$ ($0 \le i \le k < n$) satisfying

$$\sum_{0 \le i \le k < n} c_{ik} X_i X_k \ge 0 \qquad \text{for all } X \in \{0, 1\}^n.$$

Translate the configuration uniformly over the period torus, rotate it uniformly over $O(3)$, and let $X_i$ be the indicator that the image of $p_i$ lies in $A'$. Averaging the pointwise inequality and dividing by $\delta$ gives $\sum_{i \le k} c_{ik} F(r_{ik}) \ge 0$, where $r_{ik} = \|p_i - p_k\|$. Replacing each $F(r)$ by $\Omega(rt)$ defines the spectral expression $R_j(t)$ for the $j$-th cut, so $\int_{[0,\infty)} R_j(t)\,d\mu(t) \ge 0$. The verifier also supports rooted graph inequalities $X_0(\alpha - \sum_i X_i) \ge 0$ where $\alpha$ bounds the independence number of the unit-distance graph on the non-root points, although neither committed certificate uses a rooted cut.

Given a rational dual constant $B > 0$, equality multipliers $a, b \in \mathbb{Q}$, and nonnegative rational weights $y_j \ge 0$, define

$$H(t) = B + a\Omega(t) + b\cos(t) - \sum_j y_j R_j(t) = z + b\cos(t) + \sum_{k=1}^{m} d_k \Omega(r_k t),$$

where equal squared radii $r_k^2 > 0$ are combined in exact rational arithmetic. If $H(0) \ge 1$ and $H(t) \ge 0$ for every $t > 0$, then integrating against $\mu$ gives

$$\delta = \mu(\{0\}) \le \int_{[0,\infty)} H(t)\,d\mu(t) = B + a F(1) + b \int_{[0,\infty)} \cos(t)\,d\mu(t) - \sum_j y_j \int_{[0,\infty)} R_j(t)\,d\mu(t) \le B.$$

To certify $H(t) \ge 0$ on all of $[0, \infty)$:

- Finite range $[0, T]$. Since $\Omega(rt) = \int_0^1 \cos(rtu)\,du$, each term $d_k \Omega(r_k t)$ satisfies $|(d_k \Omega(r_k t))''| \le |d_k| r_k^2 / 3$. On a unit cell $[u, u+1]$ with $u \ge 1$, direct differentiation also gives $|(\Omega(r_k t))''| \le r_k / u + 2/u^2 + 2/(r_k u^3)$, which decreases with $u$. Adding $|b|$ for the cosine term yields a valid curvature bound $M$ on the cell. The linear interpolant of $H$ on a subinterval $[t_0, t_1]$ of width $h = t_1 - t_0$ differs from $H$ by at most $M h^2 / 8$. Whenever Arb certifies $H(t_0) > M h^2 / 8$ and $H(t_1) > M h^2 / 8$, we have $H(t) > 0$ on $[t_0, t_1]$. Otherwise `verify.py` bisects $[t_0, t_1]$ recursively.
- Tail $[T, \infty)$. For every $r > 0$ and $t \ge T$, $|\Omega(rt)| = |\sin(rt)| / (rt) \le 1 / (rt)$ and $|\cos(t)| \le 1$. Therefore $(z - |b|) T > \sum_{k=1}^{m} |d_k| / r_k$ implies $H(t) > 0$ for all $t \ge T$.

## Certificate summary

Each cut in both JSON files stores `kind`, a list `points` of rational three-dimensional coordinates, `data = [divisor, coefficients]` where coordinates are scaled by $1 / \sqrt{\text{divisor}}$ and upper-triangular Boolean coefficients are ordered lexicographically by $(i, k)$ including the diagonal, and a nonnegative rational `weight`.

| Quantity | `derivative-certificate.json` (primary) | `certificate.json` (legacy) |
| :--- | :--- | :--- |
| Dual bound $B$ | $14843/100000 = 0.148430$ | $93/625 = 0.148800$ |
| Measurable fractional chromatic bound $1/B$ | $100000/14843 \approx 6.737183$ | $625/93 \approx 6.720430$ |
| Unit-distance multiplier $a$ | $3042826851421 / (2.5 \times 10^{12})$ | $1216281530023 / 10^{12}$ |
| Cosine derivative multiplier $b$ | $-259767347 / (5 \times 10^{12})$ | $0$ (omitted) |
| Zero-frequency value $H(0)$ | $312500238757 / 312500000000 \ge 1$ | $1000001399563 / 10^{12} \ge 1$ |
| Constant term $z$ | $956005041 / (2.5 \times 10^{12}) \approx 0.0003824$ | $429164009 / 62500000000 \approx 0.006867$ |
| Tail floor $z - \|b\|$ | $330448547 / 10^{12} \approx 0.0003304$ | $429164009 / 62500000000 \approx 0.006867$ |
| Boolean quadric cuts | 112 (45 on 3 points, 67 on 5 points) | 11 (2 on 3, 2 on 4 active in 6-pt, 7 on 5) |
| Distinct positive radii | 806 ($r \in [0.000571, 1.000133]$) | 89 ($r \in [0.008808, 1.000412]$) |
| Certified intervals in `verify.py` | 34,757 on $[0, 32768]$ | 1,259 on $[0, 1024]$ |
| Tail start $T$ | $32768$ | $1024$ |
| Tail margin $(z - \|b\|) T > \sum \|d_k\| / r_k$ | $10.828138 > 8.281507$ | $7.031423 > 5.205106$ |
| SHA-256 | `79edbd4288f9c7a7efbc6d177b60aca3dea80306d3511c9f5fb7fc2faa4c3810` | `1fff9ec465ae1012592039142c9406948cc046ec2c3ebaafbea2fd9c8f696249` |

## Running all checks

Install Python 3.12 (or 3.10+) and pinned `python-flint==0.9.0`, then run the checksum check, both certificate verifications, and the test suite:

```sh
python3 -m pip install python-flint==0.9.0
sha256sum -c SHA256SUMS
python3 -I verify.py derivative-certificate.json --bound 14843/100000
python3 -I verify.py certificate.json --bound 0.148800
python3 -B -m unittest -v test_verify.py
```

The primary verifier prints:

```text
Verified 112 cuts, 806 positive radii, 34757 intervals, and the tail from 32768
m_1(R^3) <= 14843/100000 <= 14843/100000
```

For the legacy certificate, it prints:

```text
Verified 11 cuts, 89 positive radii, 1259 intervals, and the tail from 1024
m_1(R^3) <= 93/625 <= 93/625
```

## Search provenance and optional reproduction

The discovery process is not part of the proof trust base. The committed JSON certificates are the fixed proof inputs.

For `derivative-certificate.json`, the search started from `certificate.json` and Carson Crocker's archive ([doi:10.5281/zenodo.23887544](https://doi.org/10.5281/zenodo.23887544), file `m1r3/cert_r3a.json`). Scaled integer point configurations from Crocker's archive were converted to rational coordinates, integer hypermetric forms $S(S-1) \ge 0$ (for $S = \sum_i b_i X_i$ with $b_i \in \mathbb{Z}$) were expanded into upper-triangular Boolean quadratic form, and coordinates and dual multipliers were reoptimized together with newly mined Boolean inequalities separated against trial autocorrelations. Frequency refinement at local spectral minima lowered the sampled objective to about $0.148429236$, and rounding the dual with constant $14843/100000 = 0.148430$ produced `derivative-certificate.json`.

For the legacy sinc-only certificate `certificate.json`, `search.py` and `polish.py` reproduce the cutting-plane progression starting from `anc/rn3.dat` in the [source archive of arXiv:1804.09099v4](https://arxiv.org/src/1804.09099v4) (SHA-256 `0d884b0a70bfa1d887673e4de30e22cf5d869a4466e1e1d32d0e22a0724d5783`):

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

To replay the legacy search (requiring NumPy and SciPy):

```sh
OPENBLAS_NUM_THREADS=1 python3 -B search.py anc/rn3.dat --rounds 9 --output trial-witness.json
OPENBLAS_NUM_THREADS=1 python3 -B polish.py trial-witness.json reproduced.json --padding 0.000001
python3 -I verify.py reproduced.json --bound 0.148800
```

## Repository layout

- `derivative-certificate.json`: rational radial-derivative dual certificate proving $m_1(\mathbb{R}^3) \le 14843/100000 = 0.148430$ (CC BY 4.0).
- `certificate.json`: legacy sinc-only rational dual certificate proving $m_1(\mathbb{R}^3) \le 93/625 = 0.148800$ (MIT).
- `SHA256SUMS`: SHA-256 checksums for both certificates.
- `verify.py`: standalone exact-rational and Arb ball-arithmetic verifier supporting optional radial-derivative cosine constraints.
- `test_verify.py`: unit, independent enclosure cross-check, CLI, and tamper-resistance tests for both certificates.
- `search.py` and `polish.py`: optional floating-point search and polishing scripts for the legacy sinc-only bound.
- `.github/workflows/verify.yml`: continuous integration installing pinned `python-flint==0.9.0` and running all checksum, verification, and test commands.
- `.zenodo.json`, `CITATION.cff`, `LICENSE`: archival, citation, and license metadata.

## Attribution and license

- Software (`verify.py`, `test_verify.py`, `search.py`, `polish.py`) and `certificate.json` are licensed under the MIT License. See [LICENSE](LICENSE).
- `derivative-certificate.json` uses and adapts point configurations from Carson Crocker, *The chromatic number of $\mathbb{R}^4$ is at least 12* (version 1.1, November 2, 2026), [doi:10.5281/zenodo.23887544](https://doi.org/10.5281/zenodo.23887544) (concept [doi:10.5281/zenodo.23633553](https://doi.org/10.5281/zenodo.23633553)), licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Modifications consist of converting scaled integer coordinates to rationals, expanding hypermetric forms into upper-triangular Boolean quadratic coefficients, reoptimizing coordinates and dual multipliers, and adding newly mined Boolean configurations. For consistency and clear attribution, `derivative-certificate.json` (and the Zenodo archive record as a whole) is distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), while the Python source files and `certificate.json` remain licensed under the MIT License per [LICENSE](LICENSE).

## References

- Gergely Ambrus, Adrián Csiszárik, Máté Matolcsi, Dániel Varga, and Pál Zsámboki, *The density of planar sets avoiding unit distances*, Mathematical Programming 207 (2024), 303-327. [DOI: 10.1007/s10107-023-02012-9](https://doi.org/10.1007/s10107-023-02012-9), [arXiv:2207.14179](https://arxiv.org/abs/2207.14179).
- Carson Crocker, *The chromatic number of $\mathbb{R}^4$ is at least 12* (version 1.1, November 2, 2026), Zenodo archive containing `m1r3/cert_r3a.json` ($m_1(\mathbb{R}^3) \le 74226299721/500000000000 = 0.148452599442$). [DOI: 10.5281/zenodo.23887544](https://doi.org/10.5281/zenodo.23887544), concept [DOI: 10.5281/zenodo.23633553](https://doi.org/10.5281/zenodo.23633553).
- James Davies, *Measurable obstructions for unmeasurable colourings* (October 2026). [arXiv:2610.12301](https://arxiv.org/abs/2610.12301).
- Evan DeCorte, Fernando Mário de Oliveira Filho, and Frank Vallentin, *Complete positivity and distance-avoiding sets*, Mathematical Programming 191 (2022), 487-558. [DOI: 10.1007/s10107-020-01562-6](https://doi.org/10.1007/s10107-020-01562-6), [arXiv:1804.09099](https://arxiv.org/abs/1804.09099).
- Sergi Galán, *The density of sets in three-space avoiding the distance 1* (2026), three-dimensional certificate `m1r3` proving $m_1(\mathbb{R}^3) \le 0.15158538$ at revision `cb660f322dce47a773f347d39818ffc46e6ca72c`. [GitHub repository](https://github.com/decalion89/chromatic-number-of-the-plane/tree/cb660f322dce47a773f347d39818ffc46e6ca72c/data/forbidden_distances/m1r3).
- Fredrik Johansson, *Arb: Efficient arbitrary-precision midpoint-radius interval arithmetic*, IEEE Transactions on Computers 66 (2017), 1281-1292. [DOI: 10.1109/TC.2017.2690633](https://doi.org/10.1109/TC.2017.2690633).
- Fernando Mário de Oliveira Filho and Frank Vallentin, *Fourier analysis, linear programming, and densities of distance avoiding sets in $\mathbb{R}^n$*, Journal of the European Mathematical Society 12 (2010), 1417-1428. [DOI: 10.4171/JEMS/236](https://doi.org/10.4171/JEMS/236), [arXiv:0808.1822](https://arxiv.org/abs/0808.1822).
- King Tat Wong, *A computer-assisted upper bound $m_1(\mathbb{R}^3) \le 0.149564$ for measurable sets avoiding unit distance (certificate and short note)* (November 5, 2026), Zenodo. [DOI: 10.5281/zenodo.23972923](https://doi.org/10.5281/zenodo.23972923), concept [DOI: 10.5281/zenodo.23972922](https://doi.org/10.5281/zenodo.23972922).
