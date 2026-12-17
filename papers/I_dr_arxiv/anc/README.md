# Ancillary Verification Suite

This `anc/` directory contains self-contained exact computer-algebra checks accompanying the manuscript
*"Quantum Supersymmetry on Composite Operators in Dimensional Regularization: Anomalies, One- and Two-Loop Renormalization, and the All-Loop Holomorphic Fan Kernel"*.

## Requirements

- Python 3.10+
- `sympy` and `numpy` (scripts 1–3; scripts 4–5 use the standard library only)

All verification scripts are standalone and require no external files outside `anc/`.

## Contents

1. `verify_free_lie_open_colour.py` + `open_colour_amplitudes.json`
   - Reduces all 712 one-loop off-shell open-colour Feynman graphs for $s_1(\tilde{f}_{++}{}^A \tilde{f}_{++}{}^B)$ (`14` graphs at $g^2$, `110` graphs at $g^3$, `588` graphs at $g^4$) symbolically over $\mathbb{Q}[C_2(\mathfrak{g})]$ onto the canonical $(k-2)!$-dimensional Del Duca-Dixon-Maltoni (DDM) half-ladder Jacobi basis (`2` combs at $g^2$, `6` combs at $g^3$, `24` combs at $g^4$).
   - Verifies exact rational zero residual (`0`, no numerical Lie-algebra specialization) for all poles, non-BPS projections, one-site Casimir contractions, two-site covariant completions, and Jacobi pair-counterterm cancellations across every compact Lie algebra $\mathfrak{g}$.

2. `verify_bmhv_defects.py`
   - Verifies four-dimensional Fierz vanishing versus $d=6$ evanescent survival of the bulk Batalin-Vilkovisky defect $\frac{1}{2}\{S,S\}|_{\lambda\lambda D^\ddagger}$.
   - Verifies the relative sign of the antifield restoring counterterm variation $\{S, ((\gamma_5\xi)\lambda^\ddagger)^2\}$ on an exact periodic lattice.
   - Verifies the chiral-matter BMHV Majorana continuation $Q_-$ variations and the symmetric-generator identity $(t_A)_{(IJ)}$ governing the evanescent BRST defect $\Delta_{\mathrm{BRST}}$.

3. `verify_all_loop_fan_ward.py`
   - Verifies the linear-jet dimension, spin, and ghost-number gap inequality across all 30 fields and antifields, together with the all-channel physical-charge selection rules ($\tau_{\mathrm{GH}} = 1$ uniformly on non-exact single-letter BPS towers, unconditional exclusion of $j \in \{0,1\}$ and $r = 1$ with $j \ge 3$, pure-SYM total-derivative curvature-pair cohomology $\dim\ker Q_- = k_{\mathrm{in}} + 1$ for $k_{\mathrm{in}} = 0\dots 8$, and the two-loop $2\to 2$ MS Konishi-Shizuya conjugation witness).
   - Generates all $(2n+1)!!$ unrooted leaf-labelled trivalent trees ($n = 1, 2, 3$) and classifies their output-spine lengths.
   - Verifies exact rational nested-subset Ward cancellation across 6,979 multi-loop plus 2,046 one-loop derivative output coefficients ($n = 1, 2, 3, 4$), 132 angular cone boundary-flux coefficients, and simplex volumes $\operatorname{vol}(R_n) = [(n!)^2(n+1)!]^{-1}$ plus first Taylor moments through $n = 10$.

4. `verify_covariant_letters.py`
   - Lemma `lem:cov-letters` (Section 7, covariant letters): exact check in a free graded algebra of the closure formula for $s_0(x\cdot\nabla_+)^k X$ through $k = 6$, for adjoint and matter letters of both parities, of $s_0^2 = 0$ on the generating jets, and of $(x\cdot\nabla_+)^k\mathfrak{c} + 2(x\cdot\nabla_+)^{k-1}(x\cdot\bar\lambda) \in \ker\mathrm{ev}$. Standard library only (about 8 s).

5. `verify_bv_kernel.py`
   - Lemma `lem:one-kernel` (Section 6, one kernel for bracket and measure): finite-dimensional BV algebras with field-dependent matter kernels. Checks the first line of the lemma (measure kernel = bracket kernel), the second line with its sign $(-1)^{|\Phi|+1}$ for even and odd gauge-multiplet fields and for cross-species kernels, and $\Delta^2 = 0$ with the product rule for constant kernels. Standard library only (under 1 s).

## Running All Checks

```bash
python3 anc/verify_free_lie_open_colour.py
python3 anc/verify_bmhv_defects.py
python3 anc/verify_all_loop_fan_ward.py
python3 anc/verify_covariant_letters.py
python3 anc/verify_bv_kernel.py
```
