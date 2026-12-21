# Stage 38 / deriv_g3: order-g³ test of the covariant lift on the first derivative words

[Exact curvature check and the missing dotted component](../../stage72/README.md) · [Connection pair](../../stage72/CONNECTION.md) · [Correction to the L3 and L5 numerical residuals](../../stage72/RANK.md)

Question: Paper I, Theorem `thm:alld` + Proposition `prop:covariant` (2) (`papers/I_dr_axiomatic/sections/s08_allorders.tex`)
claim that on every derivative word the two-letter part of [s₁] is, to all orders in g, the g² cell kernel read through
the symmetrized covariant lift `s08:eq:lift`. At m+n ≥ 1, dimension and J_L also allow at order g³ (channel λ̄VV)
genuinely new three-letter structures λ̄_ḃ f₊₊ f₊₊ (open colour A, B). Test: compute s₁ at order g³, c = Φ‡ = 0,
channel (λ̄, V, V), open colour, general off-shell momenta, for (∂₊ḃ f̂_A) f̂_B and f̂_A (∂₊ḃ f̂_B), and fit.

Verdict: see the end of this file. All numbers come from `out/*.json`. Patterns: **A** = (∂₊ḃ f̂_A) f̂_B, **B** = f̂_A (∂₊ḃ f̂_B), ḃ = 0.

## Method

- **Engine.** Stage 25 one-loop BMHV ring engine + quartic gluon vertex (Stage 35) + the Stage 36 off-shell reader
  (`stage36/ch3_2_3_5/lib36.py`, `ops36.py`), unchanged. All conventions and the dictionary are those of
  `stage36/ch3_2_3_5/README.md` ("Conventions and method"): weight e^S, ∇ = ∂ + g[V,·], colour F_abc on su(3),
  g = 1, finite part −2R₁ in units 1/(16π²); the engine computes s₁(𝔣_A𝔣_B) = −¼ s₁(f̂_A f̂_B); C ↔ F, C₂ ↔ −6.
  All numbers below are in these **engine units** unless stated.
- **New: derivative letters with their nonlinear parts** (`lib38.deriv_full`). Stage 36 `run_deriv.py` differentiated
  only the linear letter terms (enough at g²). At g³ both f = f_lin + f_nl and E_f = E_lin + E_nl enter with two-slot
  terms; ∂₊ȧ acts by Leibniz, i(p_X + p_Y)₊ȧ on a two-slot term. Insertion E = (∂E_f^A)f^B + (∂f^A)E_f^B, plus the
  Δ₀ ⊗ (∂f^A)f^B double insertion (empty in this channel, as at m = n = 0).
- **Runs** (`run_pat.py`, one engine process at a time, `guard.sh`/`watch.sh` = 3 GB RSS guard, `/usr/bin/time -l`):
  order g² channel (λ̄,V) emax 2+m; order g³ channel (λ̄,V,V) emax 1+m, all cubic and quartic vertices, sequences ≤ 3.
  Free derivative index ḃ = 0 for both words, plus ḃ = 1 for word A as an SU(2)_R check (verdict item 6).
- **Off-shell reading**: every λ, V, p component kept; colour sampled on 600 index tuples of su(3), seed 36; least
  squares; exact rationals read off (denominators ≤ 20000; residuals quoted).
- **Cross-check first** (`chk_00.py`): the m = n = 0 run of the new code reproduces `stage36/.../out/ff_offshell.json`
  g3_LVV graph by graph (110 graphs, 0 mismatches), and `ana38.py 0` reproduces the Stage 36 numbers (below).

- **One-site / two-site split** (`ana38.is_one_site`): colour δ_AB·(…) or a single structure constant through A or B
  = one-site; the rest (chains, c4/c5 = F_{Axu}F_{uBy} and its swap) = two-site.
- **On-shell λ̄ leg** (`ana38.onshell`): λ̄_{ȧ} → u p₊ȧ on leg 0. It kills exactly the X(V,V)·E_lin terms. The E_nl and
  connection parts of the g² E-terms are then fixed by the g² coefficients (the "E-completion" below).
- **J_L saturation** check: no λ_a, V₋, p₋ appear at g² or g³ (norm 0 for A and B).

## Basis (all in `basis38.py`; colour c4(x, y) = F_{Axu}F_{uBy}, c5(x, y) = c4(y, x); chain [p|m|q] = F_{Apu}F_{muv}F_{Bqv})

| block | content | rank (on-shell, g³) |
|---|---|---|
| (a) | one-site s07:eq:s1f with residual, differentiated: S(X) = −3E_X − ¾[V_ȧ, λ̄^ȧ]_X on each factor (`one_site`) | — |
| (b) | symmetrized covariant lift of the g² two-site kernel, s08:eq:alld weights (A: 1/3 on the ∂-factor, 1/6 on the other; B: 1/6, 1/3), four pieces −w1(DDf)λ̄, −w2(∇f)Sλ̄, +w1 Sλ̄∇f, +w2 λ̄ DDf, colour c4; ∂ → ∇, f → f₊₊ with its VV part, ∂c → −2λ̄ (`lift`, `lift_pieces`) | 1 |
| (c) | s₀-exact: 8 E-terms e1 (∇_ḃf)E, e2 f(∇_ḃE), e3 V_a∇^a∇_ḃE, e4 (∂_ḃV_a)∇^aE, each × {c4, c5} (`E_terms`); covariant-exact Q(T f∇_ḃf), T ∈ COL2 (`cov_exact`) | covexact 4 |
| (d) | derivative analogues of the m = n = 0 Wch[perm] = V_a λ̄^a f (chain colour): the nine contractions L1 (∂_ḃV_a)λ̄^a f, L2 (∂_aV_ḃ)λ̄^a f, L3 (∂_aV^a)λ̄_ḃ f, L4 V_a(∂_ḃλ̄^a)f, L5 V_ḃ(∂_aλ̄^a)f, L6 V_a(∂^aλ̄_ḃ)f, L7 V_aλ̄^a(∂_ḃf), L8 V_ḃλ̄_a(∂^af), L9 V_aλ̄_ḃ(∂^af), × 6 chains (`wch_lorentz`). Readings: **d_nat** = {L1, L4, L7} (∂₊ḃ put on one letter of Wch, free coefficients); **d′** = {L1+L2, L4…L9} (no curl); **d_all** = L1…L9 | d_nat 18, d′ 24, d_all 27 |
| (e) | λ̄_ḃ f f, factor order (λ̄, f, f), 6 chains N[ch perm] + 10 δ·F (`three_letter`) | 7 (chains 3) |

Ranks with unions: d′+e 31, d_all+e 31, e+covexact 7 (covexact ⊂ e), d_nat+e 25.
`N[ch perm]`, `Wch'[perm]`: perm = (p, q, m) as labels of the factors x, y, z (x = first factor, …) in [p|m|q].

## Cross-check m = n = 0 (`ana38.py 0`, `out/fit_00.json`, `out/chk_00.json`)

- Graph by graph: 110 graphs of g3_LVV, labels equal, 0 mismatches against Stage 36.
- g² one-site − (a): 1.1e-14. g² two-site = lift (1) + T2[c4, c5] f E (−2/3 each) + T3[c4, c5] V_a∇^aE (1/12 each), resid 1.1e-14.
- g³ one-site = (a) (ratio 1, resid 2.6e-14). |R| = 5.996 (= Stage 36), |R_on| = 5.472,
  R_on = −¼ Wch[yzx] + ¼ Wch[zyx], resid 6.2e-15 (Stage 36 numbers reproduced). With (e) added: unchanged, (e) = 0.

## Order g² (`out/fit_A0.json`, `out/fit_B0.json`)

- (a) one-site: resid 1.0e-14 (A and B).
- two-site = (b) + E-terms, resid 1.7e-14, rank 9. Lift coefficient **1**; with the four lift pieces free each is **1**
  (weights 1/3, 1/6 confirmed). E-term coefficients (B = A with c4 ↔ c5):

| | e1 (∇_ḃf)E | e2 f(∇_ḃE) | e3 V_a∇^a∇_ḃE | e4 (∂_ḃV_a)∇^aE |
|---|---|---|---|---|
| A, c4 | −13/24 | −11/48 | 1/24 | 1/16 |
| A, c5 | −3/8 | −7/16 | 1/24 | 1/48 |

## Order g³, channel (λ̄, V, V)

- (a) one-site: coefficient 1, resid 2.7e-14 (A), 2.9e-14 (B).
- Remainder R := two-site − (b at g³) − (E-completion of the g² E-terms); |R| = 25.89 (A), 27.08 (B);
  |R_on| = 18.69 (A), 19.38 (B). Fits of R_on (`resid_table`):

| basis | rank | resid A | resid B |
|---|---|---|---|
| d_nat | 18 | 14.83 | 15.30 |
| d_nat + covexact | 22 | 14.75 | 15.22 |
| d_nat + e | 25 | 11.01 | 11.64 |
| d′ | 24 | 13.27 | 13.60 |
| d′ + covexact | 28 | 13.16 | 13.16 |
| **d′ + e** | 31 | **2.7e-14** | **3.5e-14** |
| d′ + covexact + e | 31 | 4.6e-14 | 3.9e-14 |
| **d_all** | 27 | **4.9e-14** | **3.9e-14** |
| e | 7 | 13.16 | 13.80 |
| covexact | 4 | 18.61 | 19.06 |

- **Coefficients, d′ + e** (unique: d′ ∩ e = 0). A: Wch′[xyz] L8 1/2, Wch′[xzy] L8 1/2, Wch′[yzx] (L1+L2) −1/24,
  Wch′[yzx] L4 −1/6, Wch′[zyx] (L1+L2) 1/12, Wch′[zyx] L4 1/12, Wch′[zyx] L7 1/4;
  **(e): N[ch xyz] −7/24, N[ch yxz] −5/12, N[ch yzx] −1/3**, all δ·F 0.
  B: Wch′[yxz] L8 −1/2, Wch′[zxy] L8 −1/2, Wch′[yzx] (L1+L2) −1/12, Wch′[yzx] L4 −1/12, Wch′[yzx] L7 −1/4,
  Wch′[zyx] (L1+L2) 1/24, Wch′[zyx] L4 1/6; **(e): N[ch xyz] 5/12, N[ch yxz] 7/24, N[ch yzx] 1/3**, all δ·F 0.
- **Modulo the covariant-exact directions** (d′ + covexact + e): the (e) content is a single structure,
  A: Qex[c4] f[λ̄_ḃ, f] −5/12, Qex[c4] [λ̄_ḃ, f]f −3/4, **N[ch xyz] −25/24**; B: 7/24, 5/8, **N[ch xyz] +25/24**.
- **Coefficients, d_all, no (e)**: A: Wch′[xyz], [xzy], [yxz] (L1 − L2) ±1/3 (L1 1/3, L2 −1/3), Wch′[xyz] L8 1/2,
  Wch′[xzy] L8 1/2, Wch′[yzx] L1 −1/12, L4 −1/6, Wch′[zyx] L1 1/6, L4 1/12, L7 1/4. B: the same three (L1 − L2) with
  −1/3, Wch′[yxz] L8 −1/2, Wch′[zxy] L8 −1/2, Wch′[yzx] L1 −1/6, L4 −1/12, L7 −1/4, Wch′[zyx] L1 1/12, L4 1/6.
- **Why d_all needs no (e)** (`chk_curl.py`, `out/curl_0.json`): in this channel f enters only linearly, and
  L3 = (∂_aV^a)λ̄_ḃ f is λ̄_ḃ f f itself: span{Wch′[perm] L3} = span{N[ch perm]} (rank 3 each, union 3), e.g.
  Wch′[yzx] L3 = ½(N[ch xyz] + N[ch xzy]), resid 3e-15. L1 − L2 ∝ L3. So "(e) ≠ 0 with d′" and "(e) = 0 with d_all"
  are the same polynomial content: a chain-coloured λ̄ f f component.
- **Minimal sufficient Lorentz sets** (`ana38_sub.py`, `out/sub_*.json`): without (e), 5 types are needed
  (every sufficient set contains L3, or L1 and L2 separately, i.e. the curl L1 − L2 ∝ L3; 18 minimal sets); with (e), 4 types, e.g. {L1, L4, L7, L8}: A: N[ch xyz], N[ch yxz], N[ch yzx] all
  −1/3; B: all +1/3 (the (e) values change with the (d) set, because e ∩ d_all ≠ 0). d_nat with (e) is never enough:
  every minimal set (30 in all) contains the V_ḃ / λ̄_ḃ-type contraction L8 or L9; none with (e) contains L3.
- **Free lift coefficient at g³** (with d′ + e): **1**, resid 6.9e-14 (A), 3.5e-14 (B); determined: rank(d_all + e) = 31,
  32 with lift_g3 added.

## Exactness at c = Φ‡ = 0 (`chk_qexact.py`, `chk_quot.py`, `chk_joint.py`)

At c = Φ‡ = 0 and saturated J_L the image of s₀ in (λ̄, V, V) is Q(Y) + X·E_lin, Y any V-polynomial (not necessarily
covariant), Q V₊ₐ = −2λ̄ₐ. Test: P ∈ Q(Y) iff P|_{λ̄₀→V₀} is symmetric under leg 0 ↔ leg 1 (with colour C ↔ D). This is
a necessary condition for triviality only (ghost terms of a non-covariant primitive are not checked).

- Every (e) structure (6 chains, 3 δ·F) is exact in this sense (resid ≤ 4e-14). Wch (m = n = 0) is not
  (−¼Wch[yzx] + ¼Wch[zyx]: resid 12.1 of 16.8). (d) Wch′ analogues L1, L4, L7, L8: not exact (resid 4–11).
  one-site g³ total: exact (2.8e-14).
- Quotient fits (`out/quot_*.json`, E_lin generators added, A applied to every vector):

| fit of A(R) | resid A | resid B |
|---|---|---|
| d_nat | 4.97 (of 12.08) | 5.79 (of 10.97) |
| d′ | 4.2e-14 | 5.2e-14 |
| d_all | 4.2e-14 | 4.2e-14 |
| two-site − E on lift + d_all: lift coefficient | **1** (3.5e-14) | **1** (4.5e-14) |

  The lift is independent of d_all modulo the c = 0 image (`lift_independent_of_dall_mod_exact` true).
- Joint test (`out/joint_*.json`): Out − Lift at g² and g³ with one common X₁ (so the E_nl parts of the g² E-terms
  are enforced), X₂E_lin free, Wch analogues optional. Residual (|A(P₃)| = 10.37 A, 9.90 B):
  no Wch 5.66 / 7.00, d_nat 4.95 / 5.76, d′ 4.1e-14 / 3.0e-14, d_all 5.1e-14 / 2.9e-14.
  Control m = n = 0: 2.76 without Wch, 1.7e-14 with the six Wch[perm].

## Verdict

1. (a): coefficient 1 at g² and g³ for both words.
2. (b): coefficient **exactly 1** at g² (each of the four lift pieces separately) and at g³ (free fit 1, determined).
3. The g³ remainder R after (a), (b), (c) is not zero and is **not** a derivative of the m = n = 0 Wch class in the
   natural sense (d_nat: resid 14.8 / 15.3; with (e) 11.0 / 11.6). It is reproduced exactly by Wch analogues that
   include the V_ḃ-type contraction L8 (coefficients ±1/2) **plus** a chain-coloured λ̄_ḃ f f component.
4. (e) coefficients are **not zero** in the curl-free basis: A (−7/24, −5/12, −1/3), B (5/12, 7/24, 1/3) on
   (N[ch xyz], N[ch yxz], N[ch yzx]), δ·F parts 0; modulo covariant-exact terms A −25/24, B +25/24 on N[ch xyz].
   At g³ in this channel this component is identical to the curl-type analogue (∂_aV^a)λ̄_ḃ f, so it can be booked
   either as (e) or as (d); it cannot be removed by any covariant-exact term.
5. Not settled: (i) every (e) structure is s₀-exact at c = Φ‡ = 0 with a non-covariant primitive, so whether the
   λ̄ f f component is a new cohomology class or trivial needs the ghost channels at g³ ((c, V, V), (c, λ̄, V)),
   not computed; (ii) whether the Wch′ content (L8, ±1/2) is a class or trivial is decided the same way; at the c = 0
   level it is not exact. (iii) word B was run only at ḃ = 0.
6. SU(2)_R check (`out/g3_1_-.json`, `out/fit_A1.json`): word A at ḃ = 1 gives the same g² fit (lift 1, same eight
   E coefficients), (a) ratio 1, |R_on| = 18.687, d_nat resid 14.83, d′ + e resid 3.0e-14 with the same coefficients
   (incl. (e) −7/24, −5/12, −1/3), d_all resid 2.3e-14, free lift 1 (6.7e-14).

## Resources

Engine runs one at a time under `guard.sh` (3 GB RSS kill): g² 40 s / 181 MB each; g³ A 1990 s / 783 MB;
g³ B 668 s / 782 MB; g³ A ḃ = 1 672 s / 784 MB; m = n = 0 g³ 23 s / 125 MB. Analysis runs ≤ 1 GB under `memrun.sh` (3 GB kill), except one
analysis run: the first, uncompressed `chk_quot.py B 0` peaked at **4.84 GB** for 39 s (`out/quot_B0.time`; the A run
before it was not measured). It was replaced by a TSQR-compressed version (`chk_qexact.compress`, identical residuals),
rerun at 0.68 GB (`out/quotA0_c.*`, `out/quotB0_c.*`).

## Files

`lib38.py` (derivative letters), `run_pat.py` (engine driver), `guard.sh`, `watch.sh`, `chain.sh`, `memrun.sh`,
`chk_00.py`, `basis38.py`, `chk_basis.py`, `ana38.py`, `ana38_sub.py`, `chk_qexact.py`, `chk_quot.py`, `chk_joint.py`,
`chk_curl.py`; outputs in `out/` (`g{2,3}_{dA}_{dB}.json` engine data, `fit_*.json`, `sub_*.json`, `qexact_*.json`,
`quot_*.json`, `joint_*.json`, `curl_0.json`, `basis_ranks.json`, `chk_00.json`, logs, `/usr/bin/time -l` files).

## Ghost channels and redefinitions (follow-up, folder `ghost/`)

Question: is the open-colour g³ remainder of the Verdict above (items 3–5) a new class, or removable by a redefinition
δ₁ in the sense of Paper I s07:def:pair, s₁′O = s₁O + s₀δ₁O − δ₁(s₀O)? Fixed (paper): δ₁c = δ₁(cc) = 0,
δ₁f̃_B = (ig²C₂/8π²)λ‡⁻_B, δ₁(c^A f̃_B) = c^A δ₁f̃_B − (g²/16π²)C^A_{EG}κ^{GH}C_{BDH}(V₊ȧ^E λ̄^{ȧD} + iλ‡⁻^D c^E), no
(f̃, f̃) pair term. Free: Z = pair term of δ₁(c^U ∂₊ḃ f̃_X) (δ₁ commutes with ∂, δ₁((∂c)f̃) = ∂δ₁(cf̃) − δ₁(c∂f̃)), and
Y = δ₁O, any local polynomial, non-covariant allowed. One common δ₁ for g² and g³ and for every channel.

**Channels at Φ‡ = 0.** Twisted degree (c, λ̄: 1; V₊, ∂₊, λ‡⁻: 0) of s₁O is 1; J_L saturation excludes λ, V₋, ∂₋;
each extra external field costs one g; charge conjugation (fixes C, κ, s₁; reverses d_xyz) excludes d-tensors, so
the colour basis is generic (C, κ only).

| order | channel | s₁O | enters through |
|---|---|---|---|
| g² | (λ̄, V) | engine data | target |
| g² | (c, V) | 0 | (s₀ − rot)Y₂: kernel = linear-gauge-invariant ff types (dim 2 at m = 0, 6 at m = 1, = rank of the ff types), so Y = Y_cov + Y₃′ |
| g³ | (λ̄, V, V) | engine data | target |
| g³ | (c, V, V) | 0 | (s₀ − rot)Y₃′ (V₀ → −ip₀c₀) and c-type Z; must cancel |
| g³ | (c, λ̄, V), (c, λ̄, λ̄), (λ̄, λ̄, V) | — | excluded: degree 2, 3, 2 |

s₁O has no ghost channel: an external c needs a c̄ line ending on an antifield vertex, absent at Φ‡ = 0. Engine
(`run_ghost.py`, external c, orders 2 and 3, m = n = 0, A, B): **0 graphs** in all six runs; positive control of the
external-ghost path: Stage 36 c𝔣 in (Λ, c) at g² reproduced, 5 graphs, identical (`out/gh_machinery_control.json`).

**Method** (`ghost38.py`). Target y = two-site data − lift (s08:eq:lift) − ¼ Pairs_P, three blocks g² (λ̄,V),
g³ (λ̄,V,V), g³ (c,V,V). Generators: E-terms X₁ (g² and g³ tied) and X₂E_lin, covariant-exact Q(T f∇f), Y₃′ (three V's,
608), Z of λ̄V∂ type (6 Lorentz × 5 colours = 30), Z of cV∂∂ type (45), the natural Z (∂ₖ on V or on λ̄ in the paper
colour, 2). TSQR compression (`chk_qexact.compress`) gives exact least squares and ranks of the joint system over 150 su(3)
colour tuples. Engine units as above (dictionary: Paper I coefficient = −(g^k/4π²) × engine, F → C).

**Control m = n = 0** (`ghost/out/ghost_00.json`): E-terms + the paper's pair term solve every channel, residual 6.5e-14
(target 15.9), with κ_P = **1/4** exactly, i.e. −(g²/4π²)·¼ = **−g²/16π²**, the paper's coefficient. Without the
pair term: 2.15 (Y₃′ free).

**Words A and B** (`ghost/out/min_{A,B}0.json`, `../out/ghost_verdict.json`; target norms 17.20 / 17.40; 1177 columns):

| allowed δ₁ | resid A | resid B |
|---|---|---|
| no Z (E, covexact, Y₃′) | 5.05 | 5.12 |
| natural Z (α, β free) + Y₃′ | 4.90 | 4.99 |
| λ̄-type Z + Y₃′ | 4.418 | 4.511 |
| **all: E, covexact, Y₃′, λ̄-type Z, c-type Z** | **4.418** (g² 0.36, g³ 3.94, c 1.96) | **4.511** (0.28, 4.28, 1.40) |
| all + pair term P free | 4.38 | 4.50 |
| all + (∂c)f pair not tied to ∂P − Z | 4.416 | 4.508 |
| λ̄ channels only (ghost channel dropped) | 3.81 | 4.21 |
| all + (e) λ̄_ḃff (16) | 4.418 | 4.511 |
| all + Wch′ L8 (6 chains) | 1e-13 | 1e-13 |

Rank of the image 872, with the target **873**, for both words: **the residual has rank 1**. Of the 16 (e) structures
only one direction lies outside the image, and the target does not use it. Of the nine Wch′ Lorentz types alone, only
L8 = V_ḃ λ̄_a ∂^a f closes the system (every other type alone leaves ≥ 2.9). Representative, unique mod image:
A: ½Wch′[xyz] L8 + ½Wch′[xzy] L8; B: −½Wch′[yxz] L8 − ½Wch′[zxy] L8.

**Identification** (`ghost_cov.py`, `verdict.py`). With lift0 = the m = n = 0 two-letter kernel (engine):
- rep_A = −C_A, C_A := F_{AXu}V₊ḃ^X lift0_{uB}, as polynomials (|rep_A + C_A| = 4.7e-14, |C_A| = 6.46); rep_B = −C_B,
  C_B := F_{BXv}V₊ḃ^X lift0_{Av} (4.5e-14). y_A + C_A and y_B + C_B lie in the image (1.3e-13, 1.2e-13).
- Engine ∇ = ∂ + [V, ·], so (∇₊ḃ f)_A − (∂₊ḃ f)_A = F_{AXu}V₊ḃ^X f^u: **C_A is the connection term of the
  differentiated open index carried through the m = n = 0 class.** s08:eq:lift puts ∇ on the open-colour letter too.
- Total derivative: raw data D_A + D_B = i P_tot D₀ exactly (`chk_total.py`). Then y_A + y_B = ∂Y₀ − Δ (2.3e-13), where
  ∂Y₀ is the derivative of the solved m = n = 0 problem, in the image (1.6e-13), and Δ = lift_A + lift_B − ∂lift0 ≡ C_A + C_B
  mod image (7.6e-14; Δ itself 7.35 outside). So the lift fails to commute with ∂ on open colour by exactly the rotation
  of both open indices, consistently.

**Verdict.** (b) **Not removable** by any δ₁ of the allowed form: natural or general Z, general non-covariant Y,
jointly in all channels at g² and g³ (rank 872 → 873, residual 4.418 / 4.511 of 17.2 / 17.4). The natural pair choice
does not suffice, not even for the removable part. **But the obstruction is not new data.** In Paper I normalisation,
with K_AB := the m = n = 0 two-letter class
K_AB = (g²/8π²)(C_{AEU}C^U_{BG} + C_{AGU}C^U_{BE})(∇₊ȧ f₊₊^E) λ̄^{ȧG} (thm:alld line 3 at x′ = x″, contraction of thm:alld):

  s₁′[(∂₊ḃ f̃)_A f̃_B] = Lift_A + (E-terms) − g C_{AXU} V₊ḃ^X K^U_B,
  s₁′[f̃_A (∂₊ḃ f̃)_B] = Lift_B + (E-terms) − g C_{BXV} V₊ḃ^X K_A^V,

  i.e. the obstruction is −(g³/8π²) C_{AXU}(C^U_{EW}C^W_{BG} + C^U_{GW}C^W_{BE}) V₊ḃ^X (∂₊ȧ f₊₊^E) λ̄^{ȧG} for word A.
  It is −g[V₊ḃ, ·] on the differentiated open index applied to K. Equivalently, the lift of an open-colour ∂-word keeps
  ∂ = ∇ − g ad V on the open index. There is no λ̄_ḃ f₊₊ f₊₊ class: the phase-1 (e) content is removable.

The rest is removed by δ₁(c ∂f̃) = α(∂V)λ̄ + βV∂λ̄ + γ(∂·V)λ̄_ḃ, with (α, β, γ) determined (rank 3 mod E-terms and
covariant-exact terms; no Y₃′ needed; the g² block and the ghost channel are solved by the same choice; other
representatives exist only modulo the 305-dimensional null space of the full system):

  δ₁(c^U ∂₊ḃ f̃_X) − c^U δ₁(∂₊ḃ f̃_X) = −(g²/48π²) C^U_{EG} C_{XD}^G [(∂₊ḃ V₊ȧ^E) λ̄^{ȧD} + 2 V₊ȧ^E ∂₊ḃ λ̄^{ȧD} + 6 (∂₊ȧ V₊^{ȧE}) λ̄_ḃ^D],

  engine (1/12, 1/6, 1/2). It is not the natural choice: α ≠ β, and it carries the divergence term
  (∂₊ȧV₊^ȧ = f₊₊ at this order).

**Not settled.**
- (i) The covariant word (∇₊ḃ f̃)_A f̃_B was not run. The identification predicts that its remainder vanishes iff the
  (V, f̃) pair parts of s₁′ of the connection word g C_{AXU}V^X f̃^U f̃_B vanish mod image. Its V-spectator part is
  exactly C_A; the rest was not computed.
- (ii) Only Φ‡ = 0 and O(ξ): antifield channels and ξ² channels are untested.
- (iii) δ₁ is restricted to letters + pairs (no triple terms), the (f̃, f̃) pair term is kept 0, Z only at its g² (two-field) order.
- (iv) Colour basis generic: d-tensor redefinitions excluded, by charge conjugation for s₁ but not proved for δ₁.
- (v) ḃ = 0 only.

**Resources** (`memrun.sh`, `/usr/bin/time -l`, 3 GB RSS kill, one process at a time): engine ghost runs ≤ 0.08 GB;
ghost38 0: 0.32 GB, A: 1.93 GB; ghost_obs A/B: 1.91 / 1.90 GB; ghost_cov: 1.68 GB; verdict: 1.17 GB; ghost_min A/B:
**2.85 / 2.89 GB** (earlier identical runs 2.47 / 2.50 GB; under the guard, small margin). No run was killed.

**Files** (`ghost/`): `run_ghost.py` (engine, external c), `ghost38.py` (joint system, control, variants), `ghost_obs.py`
(localisation: λ̄-only, (e), d_all), `ghost_min.py` (minimal Lorentz types, representative, removable part), `ghost_cov.py`
(identification columns), `chk_total.py` (A + B = ∂(ff) on raw data), **`verdict.py` (standalone checker, numpy only,
22 checks; 26 with the comparison against the stored JSON)**; outputs `ghost/out/` (`gh*.json`, `ghost_*.json`, `obs_*.json`, `min_*.json`, `system_*.npz`) and
`out/ghost_verdict.json`. Check: `python3 ghost/verdict.py` → "all checks PASS".

**Independent check** (`ghost/jet_check.py`, exact jet algebra of `stage38/s0_algebra/jet.py`, su(3), no TSQR, no
engine-side analysis code; shares only the raw graph values). Dictionary engine → jets fitted once on the m = n = 0 g²
two-site data against Paper I (6.15) (λ̄_a → −¼ Lb_{ā}, V and ∂ indices swapped, ∂ → +ip; residual 3.7e-16), then
parameter-free. Units 1/16π² = 1, c = Φ‡ = 0; im s₀ there = Q(V-polynomials) + E·X, tested via Q(R − Σ aᵢ E·Xᵢ) = 0.
Results for (A, B) = (0,1), (2,5), (3,6), (3,3), (0,7), (6,4) (`ghost/out/jet_check.json`, 18 s, 1.09 GB):
- controls, all exact (< 1e-13 per coefficient): m = n = 0 g² = (6.15), g³ = (6.16); word A one-site = (6.19);
  word-B data at (B, A) = word-A data at (A, B).
- word A, g² and g³ jointly: data − pairs(P paper, Z stated, W = ∂P − Z) − lift + g C_{AXU} V₊ḃ^X K^U_B ∈ im s₀,
  relative residual ≤ 6.6e-15; with the coefficient of g C V K free it comes out **1.000000000000** in all six.
- without the g C V K term: relative residual 0.56–0.62 (stated Z); 0.58–0.74 with every Lorentz-covariant
  F/δ-coloured Z and W free (48 columns), 0.58–0.68 with P free too; adding g C V K brings each to ≤ 7e-15.
- other Z: Z = 0, ∂P, ∂P/2 leave 0.42–0.58, 0.34–0.42, 0.05–0.09 (0 at (0,7)); for A = B the Z-dependence cancels.
