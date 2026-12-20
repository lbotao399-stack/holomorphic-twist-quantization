# N=4 SYM: one-loop BV structure with all superconformal ghosts

Goal: how $\mathfrak{psl}(4|4)$ acts on local operators at one loop in Costello's heat-kernel BV formalism. That means the corrections $Q_1,\bar Q_1,S_1,\bar S_1,K_1,D_1$ ($P_1=M_1=R_1=0$), their relations, and the inner product in which $Q^\dagger=S$.

This folder keeps the parts of the earlier programme (`~/Desktop/N4_Costello_BV_2026-10-27` and its lanes `~/N4_BV_*`, paused 2026-11-07) that were judged trustworthy. They were re-checked where possible. Everything else was left out; the list is at the end.

The later [Stage 46](../stage46/README.md) computes both spinor signs in the conventions of [§4](definitions.md#4-conjugations), completes the $K$ Ward argument and tests all nine radial entries on $V_0,V_1,V_2$. The following inventory records the earlier checks.

## Setting

| | |
|---|---|
| space, gauge algebra | Euclidean $\mathbb R^4$; $\mathfrak{su}(N)$, adjoint fields |
| global ghosts | 62 constant ghosts of $\mathfrak{psl}(4|4)$; no auxiliary fields (closure on shell, antifield-quadratic $S^{(2)}$) |
| regulator | heat-kernel cutoff $\varepsilon$ on every edge; transfer endpoint $T$ |
| gauge fixing | square-zero, all Costello axioms: [`gauge_fixing/`](gauge_fixing/) |
| units | $u=-g^2N/(32\pi^2)$; $L=\log\frac32$; $D_1=2\gamma$ (dilatation $\Delta=2x\cdot\partial$) |

Definitions: [`definitions.md`](definitions.md).

## Results carried over

Evidence labels:
- **2E**: two independent engines agree.
- **E2-gates**: one engine, recorded in `engine_w2/gates.json` with its target and negative controls.
- **re-run**: recomputed from this folder (2026-11-26). Several gate tasks only re-read the result files that the engine's scripts wrote to `engine_w2/out.nosync/w2/`; those files are included, and their gates count as E2-gates, not re-runs.

Only data that does not depend on the representative (spectra, classes, relations) is listed.

| result | value | evidence |
|---|---|---|
| $D_1$, 20′ | $0$ | 2E (W1, W2) + DR track; re-run |
| $D_1$, Konishi | $-48u=2\gamma_K$, $\gamma_K=\frac{3g^2N}{4\pi^2}$; the same for the cutoff profiles $e^{-v^k}$, $k=1,2,3$ | 2E + DR; re-run (heat kernel); profiles: E2-gates |
| $D_1$, scalar twist two | $-32u\,h(S)$, $S\le4$ ($h$ = harmonic number) | E2-gates; re-run |
| $D_1$, fermion sl(2) | $-32u\,h(n+1)$, $n\le3$ | E2-gates; re-run |
| $D_1$, gluon sl(2) | $-32u\,h(n+2)$, $n\le1$ | E2-gates; re-run |
| $D_1$, su(1\|1) | graded cyclic spectra for $L\le6$ = harmonic action | E2-gates; re-run |
| $D_1$, su(2) | two-site density $-8u(1-P+K/2)$; cyclic spectra $L\le8$ = Heisenberg | E2-gates; re-run |
| Konishi $Q_1$ class | coefficient of $B_V$: $\beta=-12=\gamma_K/2$ (units $u$); rational, independent of $\theta$ | 2E |
| 20′ $Q_1$ class | $\beta=0$ (coboundary) | 2E |
| $K_1$ on scalar bilinears | $K_1(O_{x_O})=-(b,x_O)\,D_1(O)$ | E2-gates |
| $[K,P]=D$ on operators | $K_1(\partial_{b'}O)(0)=-(b,b')D_1(O)$: Konishi $96$, 20′ $0$ | 2E |
| $\{Q,S\}=D+M+R$ at order $\hbar$ | twist two $V_0$–$V_3$; su(1\|1), all 30 states $L\le6$ (the opposite sign fails) | E2-gates |
| $\{Q,\bar Q\}=P$ at order $\hbar$, $P_1=0$ | twist two $V_0$–$V_2$ | E2-gates |
| $[D_1,Q_0]=[D_1,S_0]=0$ | mixed twist-two family $W_0$–$W_2$; su(1\|1) $L\le5$ | E2-gates |
| classical master equation | $\{S(\xi),S(\eta)\}-QS^{(2)}=S(\tfrac12(\xi,\eta)\Delta+M+R)$; $\{S(\eta_+),S(\eta_-)\}-QS^{(2)}=S(K_b)$ | E2-gates |

The twist-two values are the known one-loop results: $\gamma(S)=D_1/2=\frac{g^2N}{2\pi^2}h(S)$.

## Contents

| folder | what | origin |
|---|---|---|
| [`definitions.md`](definitions.md) | clean definitions: quantisation, quantum differential, components, scheme freedom, conjugations, inner products, adjointness | the old manuscript's `ch08_definitions.tex`, re-read |
| [`inner_product/`](inner_product/) | $Q^\dagger=S$: [`ward_identity.md`](inner_product/ward_identity.md), a proof of the two-point Ward identity that the old adjointness theorem assumed; [`tree_level.md`](inner_product/tree_level.md), $Q_0^\dagger=S_0$ on the scalar twist-two family, including the normalisation ([`tree_probe.py`](inner_product/tree_probe.py), [`tree_gram.py`](inner_product/tree_gram.py)); [`gram1.md`](inner_product/gram1.md), one loop: $D_1$ self-adjoint, the $\mathrm{Gram}_1$ target at $N=0$, and $\mathrm{Gram}_1$ from the graphs, which meets it ([`gram1_graphs.md`](inner_product/gram1_graphs.md)) | new |
| [`gauge_fixing/`](gauge_fixing/) | the square-zero gauge fixing (`gf.tex`, `gf.pdf`); `checks.py` (130 checks, sections A–F, negative controls); the referee review in `review/` | `~/N4_BV_HK2/gf`, `gf_review` |
| [`engine_w2/`](engine_w2/) | the exact engine "W2" (frame $\Psi$, valid gauge fixing): `run_all.py`, `gates.json` (189/189), `results.json`, `notes.txt`, report `qsk_report.pdf`; core modules vendored in `vendor/` | `~/N4_BV_HK2/engine_a` + `~/Desktop/.../step2` cores |
| [`theory/`](theory/) | `freedom/` (which components are invariant, coordinate or artefact) and `bv_dr/` (dimensional reduction formulated in BV) | `~/N4_BV_DR` |
| [`reference/`](reference/) | `ch08_definitions.tex` as written; note that it predates the square-zero gauge fixing (§ below) | old manuscript |

Known stale diagnostic: the vendored `cq_fsl2.py` prints a nonzero "fermion sl2 Pn residual" (128, 768, 3584 for $N=1,2,3$; identical in the original run). It compares with the former gauge's $P_1=-\tfrac13$ value; in the square-zero gauge $P_1=0$. It is a printout, not a gate.

Re-run on 2026-11-26 from this folder: tasks TA0, TO1, TO2, TT1, TW7, TW25, 45/45 gates. TO2 is the families recomputation and takes 20 min. No module was loaded from outside the repo. `engine_w2/gates.json` is the recorded file with these tasks' gates replaced by the re-run ones; `gates_rerun_2026-11-26.json` holds the 45 alone. Two gate values differ from the recorded file in the $(c,\bar c)$ entry $\int(dc,d\bar c)$ ($0\to1$, the $j$-partner described in `notes.txt` §1); both pass against their targets.

Run: `cd engine_w2 && python3 run_all.py --list`, then `--only ID --force` to recompute a task (the cached task results are in `out.nosync/`). `cd gauge_fixing && python3 checks.py [--fast]`. `cd theory/freedom && python3 checks.py`.

## What was left out, and why

- **Numbers that depend on the representative.** Any individual coefficient containing $L$, $\log2$, $\log3$ or a free $\theta$:
  - the one-body $Q_1$, $S_1$ constants $c_Q$, $c_S$;
  - the su(1\|1) entries;
  - $F^{(1)}(\eta)$, $77/12+2L$, the $(\eta,\eta_2)$ pieces;
  - absolute Gram values;
  - the letter-level rules of the November bundle in `Documents/Codex`.

  They are artefacts of the cutoff profile or coordinates of a chosen representative (see `theory/freedom`). They remain in `engine_w2/results.json` as regression data only.
- **Engines on the old gauge fixing** (`step2/{strict,twoletter,composite_qsk,next}` as stand-alone engines), $\theta=-1/3$, $27/4+2L$, and the numbers of the old chapters 9–12. Only the core modules that W2 imports are vendored.
- **Lane W1** (junction rings): it has no `run_all.py` or `gates.json`, and its log records several retractions. Its results enter here only where W2 or the DR track agrees with them (the 2E rows).
- **The earlier $Q^\dagger=S$ lane.** Its status was "reported, not verified". It rests on the unproved hypotheses of the adjointness theorem and on a single cutoff profile. Most of its working files are iCloud placeholders that cannot be read on this machine (iCloud sync is off). It is redone here from the start.
- **Post-pause, unlogged work** (`~/N4_BV_FF`, the board after the pause, the November Codex bundle, whose QME closure claim goes beyond what was verified), and the three Desktop PDFs marked `BLOCKED_CONTAMINATED`.

## The old manuscript and the square-zero gauge fixing

`reference/ch08_definitions.tex` predates the square-zero gauge fixing:
- Two passages rely on composite kernels that exist only when $(Q^{GF})^2\neq0$: the large-distance discussion of $K_1$, and the $P_1$ remark in the radial conjugation.
- It uses $P_1=-(\tfrac13+\theta_P)$, from the former gauge fixing.

`definitions.md` keeps only statements that do not depend on these. The migration list is `gauge_fixing/migration_plan.json`.

## Next: $Q^\dagger=S$ at one loop

1. Done: the two-point Ward identity along every generator except $K_b$ ([`inner_product/ward_identity.md`](inner_product/ward_identity.md)).
2. Done, tree level on the twist-two scalar–fermion family ($V_N=\operatorname{tr}\partial^kZ\partial^{N-k}Z$, $W_N$), [`inner_product/tree_level.md`](inner_product/tree_level.md):
   - the engine's $S$-direction is exactly $\overline{\xi_w}=-\xi_w^\dagger$;
   - the free radial norms from the propagators give $\langle\psi,\psi\rangle/\langle Z,Z\rangle=8$, which matches $Q_0Z=2\psi$, $S_0\partial^a\psi=-16(a+1)\partial^aZ$;
   - $-\langle Q_0a,b\rangle=\langle a,S_0b\rangle$ holds exactly on the letters ($a\le7$) and on the two-letter traces ($N\le7$), and the opposite sign fails ([`tree_gram.py`](inner_product/tree_gram.py)).
3. One loop. Done:
   - the dilatation line $D_1=D_1^{\rm adj}$ for the tree Gram on $V_N$ ($N\le3$) and $W_N$ ($N\le2$), which needs no $\mathrm{Gram}_1$;
   - the supercharge line at $N=0$, reduced to the target $m_W-m_V=8L-\tfrac{27}4$ for the one-loop norms of $\operatorname{tr}Z\psi$ and $\operatorname{tr}ZZ$ ([`inner_product/gram1.md`](inner_product/gram1.md));
   - $\mathrm{Gram}_1$ at $N=0$ from the one-loop two-point graphs, independently of the engine: the heat-kernel minus DRED local constants of the self-energies, operator triangles and quartic bubble give $m_W-m_V=8L-\tfrac{27}4$, the target exactly. So the Gram-form identity $S_1=-Q_1^{\rm adj}+[S_0,R]$ holds at $N=0$ ([`inner_product/gram1_graphs.md`](inner_product/gram1_graphs.md), [`gram1_graphs.py`](inner_product/gram1_graphs.py)). Inputs: DRED keeps Poincaré supersymmetry; the $K_1$ terms of the radial conjugation drop out on $W_0$; $\theta^\eta=\overline{\theta^\xi}$.
   Then, on the same family:
   - $N=1,2$: $R_V$, $R_W$ as matrices, with the derivative two-body local constants;
   - the Gram-form identity as a matrix equation;
   - a second cutoff profile.
4. The radial form needs the $K$ direction: $K_1$ at finite $T$, and the Ward identity along $K_b$.
