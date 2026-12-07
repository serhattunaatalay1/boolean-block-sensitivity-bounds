# Tight Closed-Form Block Sensitivity Bounds via Chebyshev–Lobatto Divided Differences

Zero-dependency, machine-verified proofs of two improved universal upper bounds on the block sensitivity $\mathrm{bs}(f)$ (and sensitivity $s(f)$) of every total Boolean function $f:\{0,1\}^N \to \{0,1\}$:

## Main Theorems

### Theorem 1 — Exact Real Polynomial Degree
For every total Boolean function $f:\{0,1\}^N \to \{0,1\}$ with $d = \deg(f) \ge 1$:
$$s(f) \le \mathrm{bs}(f) \le \frac{2}{3}\,\deg(f)^2 + 1.$$

| Reference | Upper Bound on $\mathrm{bs}(f)$ | Leading Constant |
|---|---|---:|
| Nisan & Szegedy (1994) | $2\,\deg(f)^2$ | $2.0000$ |
| Tal (2013) | $\deg(f)^2$ | $1.0000$ |
| Proskurin (2021, *arXiv:2101.08600*) | $\frac{1}{\sqrt{10}-2}\,\deg(f)^2$ | $0.8604$ |
| Wellens (2022, *Discrete Analysis*, *arXiv:2005.00566*) | $\sqrt{2/3}\,\deg(f)^2 + 1$ | $0.8165$ |
| **This work (Theorem 1)** | **$\frac{2}{3}\,\deg(f)^2 + 1$** | **$0.6667$** |
| Asymptotic limit of this family | $c^*\,\deg(f)^2$ | $0.5820$ |

*(This confirms the $\approx 0.6\,\deg(f)^2$ regime conjectured from exact LP data by Wellens (2022), and immediately improves the constant in Wellens's Corollary 4.2 for $\mathrm{bs}(f)$ vs. $s(f)^4$, $\mathrm{DT}(f)$ vs. $\deg(f)^3$, and $C(f)$ vs. $s(f)^5$ from $\sqrt{2/3}$ to $2/3$.)*

The exact asymptotic constant $c^* = 4/(\alpha^*)^2 = 0.58198574\dots$ is given by the unique root $\alpha^* \in (\pi/\sqrt{2}, \pi)$ of
$$\sqrt{2}\cot\!\left(\frac{\alpha^*}{2}\right)\tan\!\left(\frac{\alpha^*}{\sqrt{2}}\right) = \frac{\pi^2 - 2(\alpha^*)^2}{\pi^2 - (\alpha^*)^2}.$$

### Theorem 2 — Approximate Degree and Quantum Query Complexity
For every total Boolean function $f:\{0,1\}^N \to \{0,1\}$ with $d = \widetilde{\deg}_{1/3}(f) \ge 1$:
$$s(f) \le \mathrm{bs}(f) \le \frac{15}{4}\,\widetilde{\deg}_{1/3}(f)^2 \le 15\,Q(f)^2.$$

| Reference | Bound in $\widetilde{\deg}_{1/3}(f)$ | Bound in $Q(f)$ |
|---|---|---|
| Nisan & Szegedy (1994) / Beals et al. (2001) | $6\,\widetilde{\deg}_{1/3}(f)^2$ | $24\,Q(f)^2$ |
| Wellens (2022, *Discrete Analysis*, *arXiv:2005.00566*) | $5\,\widetilde{\deg}_{1/3}(f)^2$ | $20\,Q(f)^2$ |
| Proskurin (2021, *arXiv:2101.08600*) | $\sqrt{101/6}\,\widetilde{\deg}_{1/3}(f)^2 \approx 4.1028\,\widetilde{\deg}_{1/3}^2$ | $16.411\,Q(f)^2$ |
| **This work (Theorem 2)** | **$\frac{15}{4}\,\widetilde{\deg}_{1/3}(f)^2 = 3.75\,\widetilde{\deg}_{1/3}^2$** | **$15\,Q(f)^2$** |
| Asymptotic limit of this family | $c^*(1/3)\,\widetilde{\deg}_{1/3}(f)^2 \approx 3.2547\,\widetilde{\deg}_{1/3}^2$ | $13.019\,Q(f)^2$ |

## Verification

Requires only standard Python 3 (zero third-party packages):

```bash
python3 prove_bs_deg2_theorem.py
python3 prove_quantum_bs_theorem.py
```

Both scripts verify:
- **Part 1 (Finite degrees):** 100% exact rational (`fractions.Fraction`) Farkas divided-difference certificates for all $d \in [1, 300]$ (Theorem 1) and $d \in [1, 100]$ (Theorem 2).
- **Part 2 (Asymptotic constants):** 60-digit `decimal.Decimal` solution of the closed-form transcendental equations.
- **Part 3 (All remaining degrees $d \ge 301$ / $d \ge 101$):** 60-digit `Decimal` verification of the closed-form analytic upper bound (strict convexity in rounding offsets $\delta_m \in [0,1]$, closed-form integral tails, and universal two-region gap lemma $|y_j - y_m| \ge n\sin^2(r\pi/(2d))$), proving total Farkas sum $< 1$ (`0.99253` and `0.99634`, respectively).

## Files

- `prove_bs_deg2_theorem.py` — Complete verification of Theorem 1.
- `prove_quantum_bs_theorem.py` — Complete verification of Theorem 2.
- `paper.tex` — Self-contained LaTeX proof and exposition.
- `LICENSE` — MIT License.
