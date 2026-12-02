# Unconditional Localization of Twin-Prime Parity Defects and Improved Bounded Gaps Between Many Primes

**Author:** Brian Daley (Egra, `brian@egra.ai`)
**Date:** December 2, 2026

This repository contains the manuscript, exact rational Farkas certificates, degree-22 / 265-bit interval-arithmetic enclosures, and a standalone zero-solver verifier for two **100% unconditional** localization theorems on twin-prime parity defects (**Theorems 1 and 2**) and one **conditional** improvement on bounded gaps between many primes (**Theorem 3**, conditional on Hypothesis A4).

---

## Headline Results

| Result | Standing Late-2026 Benchmark | Certified Result (This Work) | Status & Verification |
| :--- | :--- | :--- | :--- |
| **Theorem 1 — Twin-Prime Parity-Defect Localization** | $7\min(x,y) + 6\max(x,y) \ge 7$ (Pouly, `hexagon:2611.01206v1`, Nov 28, 2026) | **$2\min(x,y) + 5\max(x,y) \ge 4$** (strictly inside Pouly's relative interior: $7a + 6b \ge \frac{71}{10} > 7$) | **100% unconditional** (Heath-Brown 1982 + Weil + Deshouillers–Iwaniec 1982 Thms. 2 & 5 + Kim–Sarnak $\frac{7}{32}$ via Pascadi `arXiv:2505.00653` Props. 3.3 & 3.7; zero Selberg eigenvalue conjecture). Certified over exact $\mathbb{Q}$ across 18/18 Farkas branches (off-diagonal saving slope $1/8$, overall slope $1/40$). |
| **Theorem 2 — Elementary Weil-Only Localization** | Edge vertex $(\frac{1}{2}, \frac{7}{12})$ (Pouly, using Irving's 4th moment) | Excludes **$5\max(x,y) + 2\min(x,y) < 4 \;\land\; 4\max(x,y) + 11\min(x,y) < 8$** (already reaches edge $(\frac{1}{2}, \frac{3}{5})$, corner $(\frac{24}{47}, \frac{28}{47})$, diagonal $(\frac{8}{15}, \frac{8}{15})$) | **100% unconditional, purely elementary** (Heath-Brown + Cauchy–Schwarz + classical Weil only; zero Kuznetsov formula, zero spectral theory, zero 4th-moment reciprocal bound). Certified over exact $\mathbb{Q}$ at all 4 vertices with affine lower bounds $f_1 \ge \frac{9}{47}$ and $f_2 \ge \frac{37}{200}$. |
| **Theorem 3 — Bounded Gaps Between $m$ Primes ($H_m$)** | **Unconditional:** $H_m \ll \exp(3.8075\,m)$ (Stadlmann, *Adv. Math.* 2025; Giraudin, `hexagon:2611.00072v1`: $3.80428$).<br>**Conditional on Hypothesis A4:** $H_m \ll \exp(3.7877\,m)$ (GPT-6 Astra (OpenAI), prompted by R. Sharifi, Oct 2026 UCLA bundle) | **$H_m \ll \exp(3.78532\,m)$** ($C \le 3.7853109474$; and **$3.78537$** at the bundle's published point $(0.5284, 0.41361)$) | **Conditional on Hypothesis A4** (the unrefereed finite-exceptional Type III estimate, Prop. 3.1 of the Oct 2026 UCLA expository bundle hosted by R. Sharifi, treated as Hypothesis A4 by Allahyar–Yianni, Zenodo `24430219`, Nov 22, 2026), with **zero additional hypotheses** beyond that framework. Certified across 18/18 exact $\mathbb{Q}$ margins + 7 ordering/addback guards + exact $4\times 4$ determinant triangulation + degree-22 265-bit `mpmath.iv` strict outward enclosures ($T_{22} < 2.7 \times 10^{-16}$, weighted width $< 3.1 \times 10^{-20}$). |

### Exact Quantitative Corollaries of Theorem 1 (Unconditional)

Because the lower boundary $2\min(x,y) + 5\max(x,y) = 4$ has slope $-2/5$ (flatter than $-1$), both $x + y$ and $(1-x)^j(1-y)^k$ attain their extrema over $\mathcal{P}_{\mathrm{new}}$ at the edge vertex $(\frac{1}{2}, \frac{3}{5})$ rather than the diagonal $(\frac{4}{7}, \frac{4}{7})$:

- **Vertices:** Diagonal pushed from $(\frac{7}{13}, \frac{7}{13}) \approx 0.5385$ to $(\frac{4}{7}, \frac{4}{7}) \approx 0.5714$ ($+\frac{3}{91}$); edge pushed from $(\frac{1}{2}, \frac{7}{12}) \approx 0.5833$ to $(\frac{1}{2}, \frac{3}{5}) = 0.6000$ ($+\frac{1}{60}$).
- **Directional & diagonal Laplace decay:** $d_{\mathrm{new}}(t, u) = \frac{1}{2}\max(t, u) + \frac{3}{5}\min(t, u)$, improving $|F(m, m)|$ and $A_m$ from $O((1+m)^C e^{-(14/13)m})$ to $O((1+m)^C e^{-(11/10)m})$ ($+\frac{3}{130}$).
- **Generalized von Mangoldt $\Lambda_j$ correlations:** Uniform relative error $O((1+J+K)^C (\frac{1}{2})^J (\frac{2}{5})^K)$ for all fixed $j, k \ge 1$ ($J = \max(j,k)$, $K = \min(j,k)$), improving the equal-order base from $\frac{36}{169} \approx 0.2130$ to $\frac{1}{5} = 0.2000$ and the unequal-order base from $(\frac{1}{2})^J(\frac{5}{12})^K$ to $(\frac{1}{2})^J(\frac{2}{5})^K$.
- **Reflection separation & opposite-sign criterion:** Separation gap between $\mathcal{P}_{\mathrm{new}}$ and $R(\mathcal{P}_{\mathrm{new}})$ widens from $\frac{2}{13} \approx 0.1538$ to $\frac{1}{5} = 0.2000$, improving the opposite-sign diagonal criterion rate from $e^{12m/13}$ to $e^{9m/10}$.
- **Zero Kim–Sarnak penalty:** Replacing $\theta_{\max} = \frac{7}{32}$ by Selberg's eigenvalue conjecture $\theta_{\max} = 0$ leaves the boundary $2\min(x,y) + 5\max(x,y) = 4$ identically unchanged (the Kim–Sarnak slope $3 - 4\cdot\frac{7}{32} = +\frac{17}{8}$ remains strictly positive on $[0, u/2]$).

### Honest Scope & Open Problems

- **Twin primes ($H_1 = 2$) remain open:** Selberg's parity extremal fake-prime weight $f_{\mathrm{even}}(n) = \frac{1+\lambda(n)}{2} 1_{(n, P(z))=1}$ places its parity defect at $(1, 1) \in \mathcal{P}_{\mathrm{new}}$ and survives even under full Generalized Elliott–Halberstam ($\Theta = 1$).
- **Status of $H_1$ and Hypothesis A4:** The established unconditional bound is $H_1 \le 186$ (OpenAI, August 30, 2026); under Hypothesis A4 (the unrefereed finite-exceptional Type III estimate, Prop. 3.1 of the October 2026 UCLA expository bundle), $H_1 \le 182$ and $H_1 \le 180$ (Allahyar–Yianni, Zenodo `24430219`, November 22, 2026) have been obtained. Both closing Hypothesis A4 via peer review and pushing smooth-moduli Harman distribution past $\theta = \frac{93}{176}$ (or lowering $H_1$ to $176$ or below) remain open analytic problems.

---

## Independent Zero-Solver Verification

The standalone script [`scripts/verify_records.py`](scripts/verify_records.py) depends **only** on the Python standard library (`fractions.Fraction`) and `mpmath` (zero external LP solvers, zero `scipy`, zero `numpy`). It contains **zero `assert` statements** (all checks raise explicit `RuntimeError`), making it immune to `PYTHONOPTIMIZE=1` / `python3 -O`.

### Dependency Setup

Ensure `mpmath` is installed before running the verifier:

```bash
pip install mpmath
```

### Quick Replay (Positive Certification + 8 Negative Controls)

```bash
PYTHONOPTIMIZE=1 python3 -O scripts/verify_records.py --negative-controls
```

Expected output verifies:
1. **Theorem 1 (Unconditional):** All `18/18` exact $\mathbb{Q}$ Farkas duals (`8` empty branches + `10` certified branches with uniform off-diagonal saving slope `1/8`, overall saving slope `1/40`), Heath-Brown covering margins at all 3 vertices, zero Kim–Sarnak penalty, strict interior inclusion `7a + 6b >= 71/10 > 7`, and all exact corollaries.
2. **Theorem 2 (Unconditional, Weil Only):** All `4/4` exact $\mathbb{Q}$ vertices of the elementary Weil quadrilateral, both affine Heath-Brown lower bounds `f_1 >= 9/47 > 0` and `f_2 >= 37/200 > 0`, Type I slope `-9/20`, and Main Weil slope `-1/8`.
3. **Theorem 3 (Conditional on Hypothesis A4):** Exact $4 \times 4$ rational determinant verification of the 3-simplex triangulation of $P_E$ (`125/5184 + 625/20736 + 625/6912 = 125/864`), all `2 x 18` Section-12 and Appendix-B exact $\mathbb{Q}$ margins (using the conservative `4 delta_0 > (16/5) delta_0` strengthening in Row 3) plus `7` ordering/addback guards, and independent degree-22 265-bit `mpmath.iv` moment recomputation checking **strict directional outward containment** (`C_lo <= C_iv.a` and `C_iv.b <= C_hi`, confirming `C <= 3.78536565129812023 < 3.78537` and `C <= 3.78531094736474591 < 3.78532`).
4. **Negative Controls (`8/8` tamper attacks rejected):** Negating a Farkas dual multiplier (`NC1`), shifting the boundary to `2u + 5v >= 4.01` (`NC2`), setting $\theta_{\max} = 1$ where $3 - 4\theta_{\max} = -1 < 0$ and $E_{\mathrm{off}} > 0$ mathematically breaks Theorem 1 (`NC3`), perturbing a Theorem 2 corner outside `11u + 4v <= 8` (`NC4`), violating $\theta < 93/176$ (`NC5`), understating `C_hi` by $10^{-17}$ (`NC6`), tampering with a simplex volume (`NC7`), and violating a Section-12 Type II margin (`NC8`).

Individual tamper tests can also be run uncaught to confirm non-zero process exit status. When running `--tamper-test`, always inspect the printed `RuntimeError` message (not solely the exit code `1`, which could otherwise mask an `ImportError` if `mpmath` is not installed):

```bash
PYTHONOPTIMIZE=1 python3 -O scripts/verify_records.py --tamper-test NC3_theta_max_1_breaks_bound
```

### Integrity Check

```bash
shasum -a 256 -c SHA256SUMS.txt
```

---

## Repository Contents

- [`paper/main.tex`](paper/main.tex) and [`paper/main.pdf`](paper/main.pdf) — Complete, self-contained LaTeX manuscript and reproducibly built PDF (`\pdfinfoomitdate=1`, `\pdftrailerid{}`, `\pdfsuppressptexinfo=-1`).
- [`certificates/parity_defect_2u5v_farkas_exact.json`](certificates/parity_defect_2u5v_farkas_exact.json) — Exact rational Farkas duals (`18/18` branches) for Theorem 1 and exact rational vertex certificate (with affine lower bounds `f_1, f_2`) for Theorem 2.
- [`certificates/Hm_265bit_conditional_A4_cert.json`](certificates/Hm_265bit_conditional_A4_cert.json) — Exact rational parameters, simplex triangulation, and degree-22 / 265-bit outward-rounded `mpmath.iv` enclosures for Theorem 3 (conditional on Hypothesis A4).
- [`scripts/verify_records.py`](scripts/verify_records.py) — Standalone zero-solver replay verifier (`stdlib` + `mpmath`) with 8 tamper-rejection negative controls.
- [`SHA256SUMS.txt`](SHA256SUMS.txt) — SHA-256 checksum manifest for all repository files.
- [`LICENSE`](LICENSE) — MIT License.
