# Stage 26 / chiral: $Q_1$ of the general $\mathcal N=1$ gauge theory in BMHV

**Result (Theorem `thm:bmhv-general` in [`../report/dr_allorders.tex`](../report/dr_allorders.tex)).** For any compact gauge
algebra $\mathfrak g$, any unitary matter representation $\mathcal R$ (reducible or complex) and any renormalizable
superpotentials $W$, $\bar W$, the one-loop BMHV class of $s_1$ on ${\rm tr}(e^{\theta_1\cdot\nabla}X\,e^{\theta_2\cdot\nabla}Y)$
equals the manuscript kernel eq. (`all-16-general`). The two sides agree network by network, with the colour factors kept
symbolic, so the equality holds identically in $(\mathfrak g,\mathcal R,W,\bar W)$. It covers:

- all 16 ordered pairs of $\{c,\bar\phi,\hat\psi_+,\hat{\mathfrak f}\}$, the 10 nonzero and the 6 vanishing ones;
- the 10 gaugino-letter families $(\bar\lambda,Y)$, $(Y,\bar\lambda)$, $(\bar\lambda,\bar\lambda)$, read through $\bar\lambda\mapsto\frac12\partial_+c$;
- orders $g^2$, $g\bar W$ and $gy$. The holomorphic $W$ drops out, and so do masses and linear terms.

The equality is **exact and symbolic in $\theta_1,\theta_2$ and the external momenta**, so it holds for every derivative pattern (`ncell.py` → `ncell_gen.json`). Every DR graph is a polynomial density on the fan cell $R_1$ or its mirror, or a point mass at a corner: all Feynman-simplex nodes are the four corner exponents, and the fibres are Dirichlet integrals. 31 of 37 network–cell entries agree pointwise. The other six (in $\hat{\mathfrak f}\hat\psi_+$, $\hat\psi_+\hat{\mathfrak f}$, $c\hat{\mathfrak f}$, $\hat{\mathfrak f}c$) carry factors of $\delta=\theta_1-\theta_2$. These are derivatives of the exponent along the cell, so integrating them by parts (cells, then edges, then corners) brings both sides to the same canonical form, and the edge terms cancel. `test_ncell_ibp.py` checks that the reduction preserves the integrals ($10^{-13}$, including edge and corner terms). Independently, all patterns of total order $\le6$ (`ntaylor.py`) and the complete generating functions at random points (`nall.py`) agree. The numerical checks agree to $10^{-15}$ relative. No specific group is used anywhere: the colour side is reduced only with the
representation property, Jacobi, and the invariance of $W$ and $\bar W$.

## Regularization: sterile partners

Matter is written in Majorana form, but the hat kinetic term of a single Majorana field pairs $\psi^I\psi^J$ through
$\delta_{IJ}$. That is invariant only for a real $\mathcal R$: for $\mathbf3\oplus\bar{\mathbf3}$ it produced the non-covariant
networks $\sum_x(t_C)^x{}_A(t_D)^x{}_B$ (`cmodel.py`, the earlier runs on specific groups).

`smodel.py` instead gives every Weyl fermion a sterile partner $\chi_I\in\bar{\mathcal R}$ (Dirac completion, as in
Bélusca-Maïto–Ilakovac–Mađor-Božinović–Stöckinger, arXiv:2004.14398):
- $\langle\Psi\Psi\rangle=\langle ZZ\rangle\propto\bar{\slashed p}/p^2$ and $\langle\Psi Z\rangle\propto\hat{\slashed p}/p^2$;
- the gauge coupling is four-dimensional and chiral, and $s_dZ=0$;
- so $\Delta_{\rm BRST}=\int(s_{\rm BRST}\Psi)^TC_d\hat\gamma^m\hat\partial_mZ\propto t_A$, which is covariant.

Two facts were needed to recover the full class:
1. **Both representatives of each ghost output.** $(s_0V_+)_{\rm lin}=\partial_+c-2\bar\lambda$, so every $c$ output is summed over the external-$c$ and external-$\bar\lambda$ channels. In this scheme the class of $\bar\phi\hat\psi_+$ comes entirely from $[\Delta_{\rm BRST}\otimes O]$ in the $c\bar\lambda$ channels.
2. **The $O(\xi^2)$ parts.** $[E_O]$ with one Feynman mixing gives half of $c\hat{\mathfrak f}$ and $\hat{\mathfrak f}c$. In all other families it is zero.

## Superpotential convention
The engine's gaugino Yukawas are $-1$ times the manuscript's Feynman rules (Section 3), while its $\bar W$ Yukawa has the
manuscript's form. So the manuscript tensor is $\bar W^{IJK}=-{\tt Yb}^{IJK}$ (`gcompare.WB_SIGN`).

Check: the general model specialized to the adjoint reproduces the old adjoint DR result for $\mathfrak f\hat\psi_+$ at order $g\bar y$. Both evaluate to $-24.918256-35.882249i$ at a random point.

## Files

| file | content |
|---|---|
| `smodel.py` | sterile-partner regularization: vertices, superpotential with symbolic $y_{IJK}$, $\bar W^{IJK}$, $\Delta_{\rm SUSY}$, $\Delta_{\rm BRST}$, propagator branches |
| `srun.py` | one engine job: `python3 srun.py X Y channel part`, part $\in$ {E, DS, DB, DB_mix, E_mix, DS_mix} → `out/gen_*.pkl` |
| `guard.py` | memory-guarded job runner (per-job and total RSS caps, free-memory check; the machine is shared) |
| `cring.py` | colour keys with $F$, $\rho$, $y$, $\bar y$ (symmetric), deltas |
| `gcompare.py` | heat-kernel side eq. (`all-16-general`) as networks; reduction rules (representation, Jacobi, $W/\bar W$ invariance) |
| `ncell.py` | **exact** all-order comparison: Dirichlet pushforward to the cells, integration by parts in $\theta_1-\theta_2$, canonical form → `ncell_gen.json` |
| `test_ncell_ibp.py` | check that the integration-by-parts canonical form preserves the integrals |
| `ntaylor.py` | pattern-by-pattern comparison to total order $N$ (dense Taylor arrays): `python3 ntaylor.py gen 6` |
| `nall.py` | all-order comparison at random points (Hermite–Genocchi via the bidiagonal matrix exponential): `python3 nall.py` |
| `mechanisms.py` | which insertion carries each class → `mechanisms_gen.json` |
| `nall_gen.json`, `ntaylor_gen_N6.json` | the 26-family results |
| `runlog/` | job lists and guard logs of the runs (peak memory per job) |
| `cmodel.py`, `crun.py`, `ccompare*.py`, `rep.py`, `test_*.py`, `*_diag.py`, `gtaylor.py`, `ntaylor_su3_*.json` | the earlier $\delta_{IJ}$ Majorana scheme and its runs on specific groups, kept for the record |

## Rerun
Engine outputs (`out/*.pkl`, about 0.3 GB) are gitignored. To regenerate:

```
python3 guard.py runlog/jobs_all.txt guard_all.log --par 3 --job-gb 4 --total-gb 10
python3 ncell.py && python3 test_ncell_ibp.py && python3 nall.py && python3 ntaylor.py gen 6 && python3 mechanisms.py
```

Peak memory per job is below 3.1 GB after the engine changes in `../fp.py` and `../../stage25/bmhv.py`:
- depth-first propagator branches;
- loop-degree pruning;
- the UV projection fused with the final product.

These changes reproduce the stored outputs to $10^{-16}$.
