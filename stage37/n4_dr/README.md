# Stage 37 / n4_dr: the one-loop BV symmetry structure of N=4 SYM in dimensional reduction

Task (author, 2026-12-05): "the part I and II can have further develop to the full BV symmetry structure at one loop
of N=4 SYM". This folder computes, in dimensional regularization and from diagrams, the one-loop components of the
psl(4|4) action on local operators. It does so independently of the heat-kernel numbers of [`n4/`](../../n4/README.md)
and compares the scheme-independent data. The LaTeX drop-in for Paper I (≤ 5 pp.) is [`n4_dr.tex`](n4_dr.tex).

Units: `a := g^2 N / 16 pi^2 = -2u`, with `u = -g^2 N / 32 pi^2` the unit of `n4/`. All one-loop residues are rational.

## 1. Setting and scheme

| | |
|---|---|
| scheme | dimensional reduction (Scheme D of [`n4/theory/bv_dr/bv_dr.tex`](../../n4/theory/bv_dr/bv_dr.tex)): 10d SYM reduced to `d = 4 - 2 eps`; bosons `A_M` with `M` in a formal 10-dim space (d-dim gauge field, `4-d` eps-scalars, six scalars), one chiral 10d gaugino `lambda` (16 comp.) |
| why this scheme | supersymmetric at one loop: the arity-one breaking along `xi` is the Fierz vertex `F(xi) = 1/2 g f (lambda sigb^M lambda)(xi sigb_M lambda)`, zero in 10d. Checked: no restoring counterterm is needed along `xi` on the elementary `(lambda, A)` function (`ob_xi.py`). BMHV in the N=1 language breaks SUSY and SU(4)_R already at the two-point level; it is used only for a structural comparison (Section 4). |
| action | `S_d = int 1/4 F^2 + 1/2 lambda sigb^M nabla_M lambda` + Feynman gauge (also `xi_gf = 0, 3` for `D_1`), weight `exp(-S/hbar)` |
| ghosts | all of psl(4/4): `xi` (16 = Q + Qbar), `eta` (S + Sbar) through `eps(x) = xi + x^mu sig_mu eta`, `Delta`, `K_b`, `P`, `M`, `R` |
| classical variations | `delta A_M = eps^T sigb_M lambda`, `delta lambda = -1/2 F_MN Sigma_+^MN eps + 2 phi_m sig^m eta` (the 2 fixed by d=4 superconformal invariance, `s1_qs.py`) |
| breaking of the master equation (arity one) | `xi`: `F(xi)`; `Delta`: `2(4-d) S_d`; `K_b`: `-2(4-d) int (b,x) L`; `eta`: `(4-d) N(eta) + x-moment of F`, `N(eta) = -1/2 int F_MN lambda Sigma_-^MN eta`. P, M, R: none. |
| quantum differential | Paper I `def:bmhv-composite` (separated-point identity with all constant ghosts). One loop, operators continued by their 4d expressions, minimal subtraction: `D_1 O = -2 R[O]`, `Q_1(xi) O = d/dd R[F(xi).O] at d=4`, `S_1(eta) O = -R[N(eta).O] at d=4`, `R[X]` = coefficient of `(4-d)^-1` of the bridgeless one-loop graphs with one vertex X (letters' self-energies counted 1/2 in `D_1`). The `d`-dependence of a residue comes only from the d-dim loop momentum (sandwich `sum_rho sigb^rho sig^M sigb_rho = (2-d) sigb^M` or `-d sigb^M`, cross-chain contractions). |

## 2. Results (evidence labels)

Labels: **2W** = two independent evaluations in this folder agree; **X** = an independent cross-check of a different
kind (gauge-parameter independence, a different operator family, an exact relation); **D** = derived from computed
values by an exact identity. Every row is also compared with the heat kernel (last column).

| quantity | dimensional reduction | evidence | heat kernel (`n4/`) |
|---|---|---|---|
| `D_1` on 20', Konishi | `0`, `24a = -48u = 2 gamma_K`; graph by graph (Feynman): gluon exchange `+1` (both), quartic bubble `+1` (20'), `-5` (K), self-energies `-2`; per 1/eps in units `a` x tree, `D_1 = -4 x total` | 2W (engine; independent index contraction for the quartic, analytic UV algebra for gluon and self-energy) + X (`xi_gf = 0, 1, 3`: gluon `xi_gf`, self-energy `-(1+xi_gf)`) — `d1_scalar.py` | `0`, `-48u` |
| scalar two-site density | `4a (1 - P + K/2)` exactly; su(2): `4a (1-P)`; cyclic su(2) spectra L ≤ 8 = Heisenberg | 2W (open-colour pair kernel fitted to `f f` structures with zero residual; length-2 colour-singlet values) — `su2_density.py` | `-8u (1-P+K/2)` |
| scalar twist two, `S ≤ 4` (and `≤ 6`) | eigenvalues `16a h(j)`, `j` even `≤ S`, on `tr nabla_+^a Z nabla_+^(S-a) Z`; the open two-site spectrum is `16a h(j)` for all `j ≤ S` (0, 16, 24, 88/3, 100/3, 548/15, 196/5 at S = 6). Without the Wilson-line graphs of `nabla_+` (ordinary derivatives) the S = 2 value would be 16/3: the covariant derivative matters in Feynman gauge | 2W: engine (numeric, covariant operator) vs light-cone Feynman parameters (`twist2.py`): gluon-exchange and quartic families equal exactly at every computed (a, S); Wilson-line family: 2 prefactors fixed by 8 equations at S ≤ 2, after which all 15 engine families at S = 3, 4 (`out/twist2_cov_3_4.json`) equal the predictions; 26/26 families equal (`out/twist2_methodA.json`); engine eigenvalues S = 0..4 = 16 h(j) | `-32u h(S)` |
| Konishi class of `Q_1` | `Q_1(xi) Q_0(xi') K = 6a B_V = (gamma_K/2) B_V`, i.e. `beta = -12` in units `u`; residual after `B_V` and `Im Q_0` = 0 | 2W (two evaluations of `d/dd`: formal Clifford realisation and d-dim identities) + engine check of the d=4 residues case by case + X (`= D_1(K)/4`) — `q1_fierz.py` | `beta = -12` (2E) |
| 20' class of `Q_1` | `0` (in `Im Q_0`; zero for `T` = diag(1,1,-1,-1,0,0)) | as above | `0` |
| generic pair | `Q_1(xi) Q_0(xi') K = a [6 sum_mu (xi sigb_mu lam)(xi' sigb_mu lam) + 3 sum_m (xi sigb_m lam)(xi' sigb_m lam)]` | 2W | — |
| `D_1` at weight 5/2 (`phi_m lambda_beta`, 96 ops) | spectrum `24a` (x16), `0` (x80); `Q_0 K`, `Q_0 O_20'` are eigenvectors (24a, 0) for Q- and Qbar-type `xi`; self-energies (Feynman) `pi_A = -2`, `pi_lambda = -4` | X: the Konishi value 24 reappears through an independent graph set (gaugino lines, Yukawa triangles) — `d1_weight52.py` | — |
| `[D_1, Q_0] = [D_1, S_0] = 0` | on the scalar bilinears and their weight-5/2 descendants: `D_1 Q_0 O = Q_0 D_1 O`; `S_0(eta)` maps the 24a-eigenspace into `C K` and the 0-eigenspace into the 20' (residuals 1e-15) | X — `d1_weight52.py` | twist-two families |
| `{Q, S} = D + M + R` at O(hbar) | on K and 20': `Q_1 O = 0`, `S_0 O = S_1 O = 0`, `S_1(eta) Q_0(xi) O = 1/2 (xi,eta) D_1 O` with the complete `D_1`: `24a` (K), `0` (20'), from the two-body graphs of `N(eta)` (per family, K, units `xi.eta`: -20, +4, +20, 0, -4, +24) | X (exact identity) — `s1_qs.py` | twist two, su(1/1) |
| `{Q, Qbar} = P`, `P_1 = 0` | `P_1 = 0` identically; `Q_1(x)Q_0(y)O + Q_1(y)Q_0(x)O = 0` exactly for (Q,Qbar), (Q,Q), (Qbar,Qbar) generic pairs, O = K, 20' | X | twist two |
| `K_1` on scalar bilinears | `K_1(O_{x_O}) = -(b,x_O) D_1 O`; `K_1(d_{b'} O)(0) = -(b,b') D_1 O` = `-24a (b,b')` on K, 0 on 20' | D (the y-moment of momentum-independent residues vanishes; linearity in the test function) | the same |
| `P_1, M_1, R_1` | 0 identically (no breaking along P, M, R in DRED) | D | 0 |

Controls and negative controls:
- 10d Fierz identity exact (`max 0`), fails for 9 directions (`3.0`) — `cliff10.py`.
- d=4 residue of the Fierz triangle vanishes (Lemma: evanescent vertex), case (a) and (b) cancel (`16.97` each).
- Ob(xi) on (lambda, A): the two topologies cancel at d=4 (full tensor, 4e-12) and in d/dd (`-16 c_A + 8 c_B = 0`, `c_B/c_A = 2`) — `ob_xi.py`.
- sign flip of the Fierz vertex flips the class; a generic (non W1) pair has a non-zero classical two-gaugino part.
- the S-coefficient `kappa = 1` instead of 2 fails the d=4 invariance (residual 1.0) — `s1_qs.py`.
- 20' = 0 requires all three graph classes (gluon +1, quartic +1, self-energy -2).

## 3. Scheme dependence, and what the comparison shows

Invariant (agree with the heat kernel): the `D_1` spectra (20', Konishi, twist two, scalar density), the Konishi and
20' classes of `Q_1`, the relations `{Q,S} = D+M+R`, `{Q,Qbar} = P`, `[D_1,Q_0] = [D_1,S_0] = 0`, `K_1 = -(b,x_O) D_1`.

Scheme dependent (differ from, or have no counterpart in, the heat kernel):
- single graphs: the gluon exchange (`xi_gf`) and the self-energies (`-(1+xi_gf)`), only the sum is invariant;
- the heat-kernel representatives with `log(3/2)` (one-body constants `c_Q`, `c_S`, norms): every DR residue is rational;
- the restoring counterterm along `eta`: the residue of `N(eta)` on the elementary `(lambda, A)` function is non-zero
  in Feynman gauge (`ob_eta.py`: scalar block `-3i (sigb.p sig^m eta)`, gauge block `-2.25i (sigb.p sig^mu eta) + 3i p^mu eta`),
  the superconformal partner of the elementary anomalous dimensions. The relation `S_1 Q_0 O = 1/2 (xi,eta) D_1 O`
  holds exactly with the two-body graphs; the restoring counterterm `F_1(eta)` from the arity-one and arity-two
  equations was not constructed (open item 1);
- **the coefficient of `B_V` depends on the continuation of the operator.** With the SO(E)-covariant continuation
  `K_E = sum over the six scalars and the eps-scalars`, `Q_1 Q_0 K_E = 5a B_V`. The difference is a finite
  renormalization: the descendant contains the evanescent operator `2 sum_eps (xi sigb_eps lam)(xi' sigb_eps lam)`,
  whose minimally subtracted matrix element is the physical `+a B_V` (eps-scalar exchange); `e(Omega')` is gauge
  invariant and contributes nothing to `B_V`; the predicted shift `-1` equals the computed `5 - 6` (`lift_check.py`).
  Renormalizing evanescent operators to zero (Dugan-Grinstein) restores `6a`. So `beta = gamma_K/2` is invariant under
  finite parts that do not map `Q_0(xi)Q_0(xi')K` into `B_V`; a general weight-preserving finite part can move it.
  The fully invariant statement is the lifting identity `S_1(eta) Q_0(xi) K = 1/2 (xi,eta) D_1 K` (row above).

## 4. Comparison with BMHV in the N=1 language (structural)

Paper I's general-(g, R, W) result, `s_1(phibar_I psihat_+^J) = (i sqrt2 g^2/16 pi^2)(t_C)^K_I (t_E)^J_K lambdabar^C lambdabar^E`
(`papers/I_dr/ch06_general.tex`), applied to N=4 (R = adjoint x C^3): `(t_C t_E)^J_I = delta^J_I (T_C T_E)`, so only
the flavour trace (the Konishi part) is lifted, by `tr_R(t_C t_E) = 3N delta_CE`, and the flavour-traceless part (the
8 of SU(3) inside the 20') has zero class, as in DRED. The superpotential enters no Konishi graph at this order. A
numerical comparison of the normalization with `beta` would need the N=1 <-> 10d dictionary of fields and of `B_V`;
it was not done (open item 2).

## 5. Files

| file | role |
|---|---|
| `cliff10.py` | symmetric 16x16 `sig^M, sigb^M`, Clifford/Fierz checks, W1-type pair `(xi, xi')` |
| `engine.py` | Wick engine: monomial vertices of `-S_E`, automatic Grassmann signs, explicit SU(2)/SU(3) colour, one-loop single-cycle enumeration, residues by exact sphere designs (24-cell, 600-cell) and, for external momenta, a contour average in the loop scale |
| `formal.py` | formal Clifford algebra of DRED to first order in `d-4` (hat and eps directions realised with the 10d chirality; per-chain normalised traces) |
| `d1_scalar.py` → `out/d1_scalar.json` | `D_1` on the scalar bilinears, three gauges, independent quartic contraction |
| `su2_density.py` → `out/su2_density.json` | planar two-site density, su(2) spectra |
| `twist2.py` → `out/twist2_methodA.json`; `twist2_cov.py` → `out/twist2_cov_S2.json`, `out/twist2_cov_3_4.json` | twist two: light-cone Feynman parameters (incl. Wilson-line graphs, S ≤ 6) and the engine with the covariant operator |
| `run_all.sh` | recomputes everything in sequence |
| `q1_fierz.py` → `out/q1_fierz.json` | Konishi and 20' classes of `Q_1`; generic pairs; `{Q,Qbar} = P`; controls |
| `lift_check.py` → `out/lift_check.json` | continuation dependence of the `B_V` coefficient explained |
| `ob_xi.py`, `ob_eta.py` → `out/ob_*.json` | obstructions on the elementary `(lambda, A)` function |
| `s1_qs.py` → `out/s1_qs.json` | `S_1` from `N(eta)`, `{Q,S} = D + M + R` |
| `d1_weight52.py` → `out/d1_weight52_xi1.json` | `D_1` on the 96 weight-5/2 operators, `[D_1,Q_0] = [D_1,S_0] = 0` |
| `n4_dr.tex` | LaTeX section for Paper I, about 3.5 pages (compiled standalone with Paper I's preamble: 0 errors, 0 overfull boxes). Three references (`def:bmhv-composite`, `eq:bmhv-allloop-shat`, `eq:bmhv-covariant-census`) resolve inside Paper I; citations `Stockinger2005`, `PaperIII` exist there, and `Siegel1979`, `MZ2003`, `Beisert2004`, `DuganGrinstein` are supplied as `% BIBITEM:` lines at the top of the file |

Run: `./run_all.sh` (sequential, one process at a time; peak resident memory 523 MB for `su2_density.py`, 134 MB for `d1_scalar.py`, < 75 MB otherwise; logs with `/usr/bin/time -l` in `out/*.log`). All scripts except the twist-two engine run take < 2 min each; `twist2_cov.py` (S = 3, 4) takes about an hour. All outputs in `out/` were recomputed with `run_all.sh` after the last engine change (2026-12-05).

## 6. Open items

1. The restoring counterterm along `eta` (`F_1(eta)` with the arity-two equation along `(xi, eta)`) was not
   constructed. The relation `{Q,S} = D` holds with the two-body graphs of `N(eta)`, which already carry the complete
   `D_1`. The part of a restoring term that reaches scalar bilinears acts on the gaugino letter as a multiple of `S_0(eta)` (`lambda -> z A_I sig^I eta`),
   so it would shift the ratios `S_1 Q_0 O / S_0 Q_0 O` on K and on the 20' by the same constant; the two independent
   values 24a and 0 leave no room for it on these operators, but its explicit form was not derived.
2. Numerical BMHV (N=1 language) value of the Konishi class in the `B_V` normalization (dictionary of fields).
3. `{Q,S}` and `{Q,Qbar}` on twist two with derivatives and on su(1/1) (the heat-kernel families); `K_1` from explicit
   y-moment graphs rather than the identity.
4. Fermion and gluon twist two; two loops (Konishi `gamma^(2)`, where the evanescent scheme starts to matter).
