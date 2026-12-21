# Stage 36 / ch7_1: audit item Ch7-1 (thm:path, the two-loop gauge-homotopy primitive u₂)

This folder answers `[CLAUDE-AUDIT: Ch7-1]` of `CLAUDE_CALCULATION_AUDIT_AND_HELP_REQUEST.md` (Part IV): the explicit
two-loop transport u₂ along Q_std → Q_mid → Q_split of thm:path (`article_current/sec5_paqft_transfer.tex` §7.2,
`article_rewrite/ch05_twist_map.tex`), SCORE.md item D4.

Units: 1/(16π²) per loop, couplings written out or stripped as stated. "Segment 1" is QGF_{t,0} = (1−t)Q_std + tQ_mid,
"segment 2" is QGF_{1,t′} = (1−t′)Q_mid + t′Q_split (C136). Engines: the two-loop engine of stage31/twoloop
(convention C111) for the two-loop scans, the one-loop engine of stage36/ch6_0_3 (convention C135) for the one-loop
transport. Every statement below that is about zero/nonzero, t-independence or linearity is convention-free; where a
sign matters the convention is named.

## Verdict

| part of the request | verdict |
|---|---|
| 1. u₂ as a sum of graphs | **Completed**, with one correction to the expected form. u_t is the dt-component of the local quantum differential of Costello's family over Ω*([0,1]). Its graphs are those of s_n with one marked element (P′_t on an uncut line, or R_t(ε) on the cut line), **plus** {J_t^loc, ·}, where J_t^loc is the local part of the family's dt-action (the defect O′_u of the proof of thm:path). The one-loop×one-loop terms belong to T_path = P exp(−∫u): T₂ = −U₂ + ∫₀¹ u_{1,t} U₁(t) dt. They also appear as the dressing subtractions inside u₂. Section 2. |
| 2. u₂ explicitly on a class | **Completed at the integrand level; the integrated values are open.** Every planar two-loop graph on three-letter words was run, along both segments: 7 topologies, every cut, every mark, every field on every line. Words: tr(𝔣𝔣𝔣) for the marked graphs; tr(𝔣𝔣𝔣), tr(c𝔣𝔣), tr(φ̄𝔣Ψ) for the unmarked ones. **Segment 2:** every marked numerator on projected outputs vanishes identically, so π⊗π u₂ = 0 along t′. This is proved by a block argument and checked. **Segment 1:** the marked numerators vanish for every graph except the fan with the mark on a rail (cut on a spoke) or R on a rail. All of these are exactly linear in the antiholomorphic loop momenta, with output (𝔣,𝔣). Their ε→0 limit is therefore a single-pairing proper-time integral, written explicitly. These integrals were not evaluated. Section 4. |
| 3. ħ² relation of thm:path | **Proved in general, checked on the protected sector.** ∂_t ŝ_t = [ŝ_t, u_t] follows from ŝ_fam² = 0. At ħ² it reads s₂^{(1)} − s₂^{(0)} = ∫₀¹[s_{1,t}, u_{1,t}]dt + [s₀, U₂], equivalently ŝ_split T_path = T_path ŝ_std. Restricted to three-letter words with projected outputs, the left side vanishes pointwise along both segments, and π⊗π u₂^{3→2} drops out of the right side. The one-loop ingredients were computed from graphs: the kernel identities hold exactly, and Q u₁^{22} reproduces every log(3/2) term of ∂_tΘ_t on 30 ordered pairs (all except (f̂,f̂), both segments). The rational part needs the marked 2→1 bubbles (computed) and J_t^loc (not computed). Sections 3, 4. |
| 4. the class of s₂ is gauge independent | **Confirmed, pointwise, along the whole path.** On the holomorphic plane, the projected numerator of every two-loop graph on tr(𝔣𝔣𝔣), tr(c𝔣𝔣), tr(φ̄𝔣Ψ) is independent of t and of t′ (symbolic path parameter, every topology and cut). By the saddle lemma of stage31 this numerator is the whole 3→2 class, so the fan Q₂ is the same at every point of both segments. Section 5. |
| discrepancy | **eq:Pt-prime-homotopy (article_current):** the relative sign between ∂_t(∂_{P_t}) and the boundary terms is inconsistent with its own proof. Correct form: [Q_BV+δ_susy, ∂_{P′_t}] = σ(∂_t ∂_{P_t} + ∂_{R_t(ε)} − ∂_{R_t(L)}), with one convention sign σ. Our rewrite's kernel form [Q_BV+δ_susy, P′_t] = ∂_tP_t + R_t(ε) − R_t(L) is correct. Section 6. |

## Answer to audit Ch7-1

**What u₂ is.** Take a segment (1−t)Q₀ + tQ₁ with [Q₀,Q₁] = 0, and write dG := Q₁ − Q₀.

Costello's family over Ω*([0,1]) has generalised Laplacian [Q + d_dR, QGF_t] = H + dt·dG. Its heat kernel and propagator are therefore (dt on the left)

  K̃_ℓ = K_ℓ − dt R_t(ℓ),  R_t(ℓ) = dG ℓK_ℓ;    P̃(ε,L) = P_t(ε,L) + dt P′_t(ε,L),  P′_t = QGF_t dG ∫_ε^L ℓK_ℓ dℓ.

At the kernel level these obey (Q⊗1 + 1⊗Q + d_dR) P̃ = K̃_ε − K̃_L. Its dt-component is the rewrite's eq:Pt-prime-homotopy, checked at the numerator level on every pair of fields in both engines (Section 3).

The local quantum differential of the family is ŝ_fam = dt ∂_t + ŝ_t + dt u_t, and ŝ_fam² = 0 gives ∂_t ŝ_t = [ŝ_t, u_t]. Expanding u_t = ħu_{1,t} + ħ²u_{2,t} + ⋯, the two-loop term is

  u_{2,t} O = lim_{ε→0} [ Σ_{two-loop Γ ∋ O} ( Σ_{c, m≠c} I_{Γ,c}(Ǩ_ε on c; P′_t on m; P_t elsewhere) + Σ_c I_Γ(−R_t(ε) on c; P_t elsewhere) )
        − (one-loop P_t-dressings of the local vertex u_{1,t}O) − (one-loop dressings, with one P′_t line, of the local vertex s_{1,t}O)
        + (dt-parts of the counterterm terms s₀(O^CT) + {S^CT,O} − (s₀O)^CT) ]_irr  +  {J^loc_{2,t}, O}₀

  (the one-loop J^loc_{1,t} enters u_{1,t}, and through it the dressing subtraction of u_{1,t}O).

Here J^loc_{n,t} is the local dt-part of the bare family action needed for the family master equation. The proof of thm:path removes a local defect O′_u. Its s₀-exact part is ±s₀J^loc_t. Its class, if any (a finite change of the couplings along the path), is absorbed by the shift S_{int,t} ↦ S_{int,t} − ∫₀^t O′_u du used in that proof, and then enters ŝ_t through {δS_t, ·}.

{J^loc_t, ·} acts on a word as a derivation, so on three-letter words it has no 3→2 part.

The transport between the endpoints is

  T_path = P exp(−∫₀¹ u_t dt) = 1 − ħU₁ + ħ²(−U₂ + ∫₀¹ u_{1,t} U₁(t) dt) + O(ħ³),  U_n = ∫₀¹ u_{n,t} dt,  U₁(t) = ∫₀^t u_{1,t′}dt′,

and it satisfies ŝ_split T_path = T_path ŝ_std (T_path = T^{(t′)} T^{(t)} for the two segments). At ħ² this is

  s₂^split − s₂^std = [s₁^std, U₁] + ∫₀¹ [[s₀, U₁(t)], u_{1,t}] dt + [s₀, U₂] = ∫₀¹ [s_{1,t}, u_{1,t}] dt + [s₀, U₂].   (★)

This is stage24's (T1) and the defining relation of thm:path at ħ².

**Explicit two-loop data on three-letter words** (the words on which Q₂ acts). Outputs are projected onto holomorphic zero-form letters by π, so the results are for π⊗π u₂^{3→2}.
- **Segment 2 (Q_mid → Q_split).** Every kernel along t′ is block diagonal for E = ι(E_hol) ⊕ E_ac:
  - H pairs ι(E_hol) with itself;
  - A₀, A_h, dG = A_h − A₀, P′ = A₀A_h and R pair E_ac with itself;
  - the cut pairs each summand with itself.

  The E_ac-lines form a subgraph that avoids the operator (letters vanish on E_ac) and the projected outputs. A cubic vertex with exactly one E_ac leg vanishes (stage24 split_facts (3); the W̄ vertex is the exception), so every vertex of the subgraph has degree ≥ 2 in it. In every 3→2 topology the interaction vertices span a forest, since every loop passes through O, and a nonempty forest has a leaf. The subgraph is therefore empty.

  So every marked graph vanishes on W̄-free words, and the unmarked ones carry H alone. The argument holds for every graph whose loops all pass through O, in particular every n-loop fan. Run: all 3 non-quartic topologies × 5 cuts × (4 marks + R) on tr(𝔣𝔣𝔣) give exactly zero (`out/scan_seg2bbb_*`). Hence π⊗π u₂^{3→2} = 0 along t′.
- **Segment 1 (Q_std → Q_mid).** dG = −X (the mixing blocks Q_in + Q_out) and P′ = −(H + A₀)X.
  - Bubble A and bubble B: every marked numerator vanishes, for all cuts and marks.
  - Fan: the numerator is nonzero exactly for P′ on a rail (L3 or L4) with the cut on a spoke (L0, L1, L2), six channels, and for R on a rail (L3 or L4), two channels with equal values.
  - Output letters: (𝔣,𝔣) in every case.
  - With the loop momenta written as a holomorphic part plus δ times an antiholomorphic part, every nonzero numerator is **exactly linear in δ** (8 of 8 channels).
- **What survives the ε→0 limit.** Rescale τ = εu. A marked graph carries the extra weight τ_m (or ε for R). A term with k Gaussian (q₊,q₋) pairings then scales as ε^{1−k}. So the finite part is the k = 1 term, and since the numerators are linear in q₋, that term is the whole of it:

  π⊗π u₂^{3→2}|_fan = Σ_{(c,m)} (1/16π²)² ∫_{[1,∞)⁴} d⁴u w_m [U^{−2} Σ_{I,J} ½(A^{−1})_{IJ} ε^{ȧḃ}∂_{I+ȧ}C_{J,ḃ}(q̄(u))]^{u_c=1}_{u_c=0},

  with C the q₋-coefficient of the projected numerator, A the Kirchhoff matrix, q̄ the holomorphic saddle, w_m = u_m (P′) or 1 with no subtraction (R). By the twisted weight its value is a multiple of ε(p₁,p₂) 𝔣(p₁)𝔣(p₂) per colour structure. **These eight integrals were not evaluated** (Section 7).
- **Where this piece enters (★).** On the holomorphic plane πQ_lin = ∂̄π annihilates zero-form outputs, and Q_lin x = O(p₋) on BPS inputs. So [s₀, u₂^{3→2}] has no projected 3→2 part. π⊗π u₂^{3→2} is therefore pure transport data, invisible to (★) at ħ² and to the class of s₂.

**Checks performed.**
- Kernel identities, numerator level, both segments, every pair of fields: [Q, P_t] = k² K, [Q, dG] = 0, [Q, P′] = k² dG. Run in the C111 engine at a generic 4D momentum (`marked_lines.py`, 1600 pairs per segment), and in the C135 engine symbolically (`check_k2`, all letter pairs, c = −1 uniformly).
- The C135 Wick form of the cut reproduces the engine's antibracket cut graph by graph, with one sign σ_m = −1 for each of the three cut lines. The Wick bubble reproduces stage36/ch6_0_3's bubble engine with ratio +1 (15 cases).
- One-loop transport from graphs, u₁^{22} = W(K,N′,P) + W(R,P,P): the log(3/2) parts satisfy ∂_tΘ_t = Q u₁^{22} − u₁^{22}(Qx) exactly. This holds on 30 ordered pairs: the 15 pairs other than (f̂,f̂), on both segments (symmetrised, two colour models, `out/u1_logcheck.json`). Nine of them carry log(3/2) in ∂_tΘ_t on segment 1: (c,f̂), (f̂,c), (φ̄,ψ̂), (ψ̂,φ̄), (ψ̂,ψ̂), (φ̄,f̂), (f̂,φ̄), (ψ̂,f̂), (f̂,ψ̂). On every pair run, u₁^{22}(Qx) = 0.
- Unmarked two-loop numerators: 90 rows (fan, bubble A, bubble B × 5 cuts × tr(𝔣𝔣𝔣), tr(c𝔣𝔣), tr(φ̄𝔣Ψ) × 2 segments). All are independent of the symbolic path parameter on the holomorphic plane, and 66 are nonzero (`out/summary.json`).

**What remains open.**
1. The eight single-pairing integrals above, i.e. the numerical value of π⊗π u₂^{3→2} on tr(𝔣𝔣𝔣) along segment 1. The other words were not run with marks.
2. The unprojected (acyclic-sector) outputs of u₂^{3→2}, and all of u₂^{2→2}. The latter is the s₀-exact part of s₂^std asked for in SCORE D4: two-loop graphs with four cubic vertices and one-loop subdivergences on two-letter words. It was not attempted within the memory cap.
3. J^loc_{1,t}, the local dt-action at one loop, from the marked bulk two- and three-point graphs. Without it the rational part of the one-loop relation does not close. The structural reason, checked: u₁^{21}(s₀^{(1)}Y) ≠ 0 for Y = ψ̂, f̂ along segment 1. The single-letter relation then forces u₁^{11} = {J^loc,·} ≠ 0 there; it is zero for every letter along segment 2.

Peak memory: 1.34 GB (scan_marked.py, fan with symbolic δ, segment 1), under the 1.5 GB cap, with one heavy process at a time. The other two-loop runs peaked between 0.46 and 1.28 GB (`out/*.time`). The one-loop runs stayed ≤ 0.08 GB.

## 1. Setting and notation

Gauge path (C136, lem:gauges): Q_std = Q_hol^b + Q_in^b + Q_out^b + Q_ac^b, Q_mid = Q_hol^b + Q_ac^b, and Q_split = Q_hol^b + (−∇²)P_ac0. In the engine's matrix language these are H = ΠG₀Π, X = Q_in + Q_out, A₀ = Q_ac, A_h = q²h.

| segment | QGF | dG = Q₁ − Q₀ | G′ = QGF·dG | kernel type of P′ |
|---|---|---|---|---|
| 1 (t) | H + A₀ + (1−t)X | −X | −(H+A₀)X | mixed Π ↔ (1−Π) |
| 2 (t′) | H + (1−t′)A₀ + t′A_h | A_h − A₀ | A₀A_h | (1−Π)⊗(1−Π) |

The following were checked symbolically in t for both blocks of both multiplets (`marked_lines.py` → `out/marked_lines.json`):
- QGF_t² = 0;
- [M, QGF_t] = q²;
- [M, dG] = 0;
- dG² = 0;
- {QGF_t, dG} = 0;
- G′ is t-independent;
- [M, G′] = q² dG.

## 2. The transport from the family of gauges

**2.1 Family kernels.** We have [d_dR, QGF_t] = dt·dG, and dt·dG commutes with H. Hence e^{−ℓ(H + dt dG)} = K_ℓ − dt·ℓ dG K_ℓ.

Moving QGF_t past dt gives P̃ = ∫QGF_t K̃ = P_t + dt QGF_t dG ∫ℓK = P_t + dt P′_t.

At the kernel level, (Q + d_dR)P̃ = (K_ε − K_L) + dt ∂_tP − dt[Q,P′] = K̃_ε − K̃_L ⟺ [Q, P′] = ∂_tP + R(ε) − R(L). This is the rewrite's eq:Pt-prime-homotopy. Its proof is the integration by parts ∫_ε^L ℓ(−∂_ℓK_ℓ) = εK_ε − LK_L + ∫K.

**2.2 The local differential of the family.** Take the cut-graph formula eq:check-Keps-derivation and replace the kernels by the family ones (Q → Q + d_dR, P → P̃, K → K̃, S^B → S^B + dt J^B). It then gives ŝ_fam = dt∂_t + ŝ_t + dt u_t. The dt-coefficient u_t collects:
- (a) every cut graph of ŝ with one P′_t on an uncut line;
- (b) every graph whose cut line carries −R_t(ε) (R_t(0) = 0, so there is no contact subtraction);
- (c) the dt-parts of the counterterm terms;
- (d) {J^B, O}_ε → {J^loc_t, O}₀.

The family master equation fixes J^B. With minimal subtraction at each t, the dt-part of the family obstruction is a local cocycle O′_t, the "local defect O′_u" of the proof of thm:path. Its exact part is ±s₀J^loc_t, and its class is absorbed into S_{int,t}. Expanding ŝ_fam² = 0 in dt gives ∂_tŝ_t = [ŝ_t, u_t].

**2.3 Order by order.**
- u₁ = (a)+(b) at one loop + {J^loc_{1,t},·}.
- u₂ = (a)+(b) at two loops, minus the dressing subtractions (the one-loop P-dressing of u_{1,t}O and the one-loop P′-dressing of s_{1,t}O), plus the counterterm dt-parts, plus {J^loc_{2,t},·}.

The relation ∂_tŝ_t = [ŝ_t, u_t] gives:
- at ħ: ∂_t s_{1,t} = [s₀, u_{1,t}];
- at ħ²: ∂_t s_{2,t} = [s_{1,t}, u_{1,t}] + [s₀, u_{2,t}].

Integrating gives (★). T_t with ∂_tT_t = −u_tT_t gives T_path and ŝ_split T_path = T_path ŝ_std. The equivalence of the two forms of (★) is the identity ∫∫_{t′>t}[s₀,u_t]u_{t′} = ∫[s₀,U₁(t′)]u_{t′} (written out in `Ch7-1.tex`).

**2.4 Letter grading.**
- u_n has twisted weight 0 and s_n has weight 1, so on BPS words u₂^{3→2} has two holomorphic derivatives: a multiple of ε(p₁,p₂)EE′ on the plane.
- {J^loc,·} is a derivation, so it has no 3→2 part.
- [s₀, ·] raises the letter number or keeps it (Q_lin). So the 3→2 class of s₂ is untouched by U₂, by U₁ (letter-nondecreasing) and by J^loc. This is the content of prop:letter-grading-invariance, checked graph by graph in Section 5.

## 3. One loop: u₁ from graphs (C135 engine)

Files: `oneloop_u1.py` (kernels, marked engine, marked integrals), `oneloop_run.py`, `oneloop_bubbles.py`, `oneloop_check.py`, `logcheck.py`, `calib_bubble.py`.

**Kernel of an operator A**: ⟨u(−k) v(k)⟩_A = s_{|A|}(u){conj v, v}[A u(−k)]_{conj v}.
- s₁(u) = (−1)^{|u|+1} is the c135 prop_numerator rule.
- s₀(u) = (−1)^{|u|} is the rule for even A; for A = id it is Δ(ab) = (−1)^{|a|}{a,b}.
- Odd kernels (the heat kernel K and P′) are Wick-contracted with the extra sign (−1)^{Σ parities left of the pair}.

**Checks:**
- (k1) The Wick heat-kernel cut equals the engine's antibracket cut graph by graph, with σ_m = −1 for m = 1, 2, 3 (pair (c,f̂), both families).
- (k2) ⟨Qa, b⟩_{N′} + (−1)^{|a|}⟨a, Qb⟩_{N′} = c k²⟨a b⟩_dG on every letter pair, with c = −1 uniformly on both families (`out/k2_test.json`). Here N′ represents −P′, so the family kernels in this convention are P̃ = P − dt N′ and K̃ = K − dt R.
- Bubbles: the Wick form equals c135_bubbles' engine with ratio +1 (15 component pairs with a nonzero cut bubble, both cut lines; `calib_bubble.py`).

**Normalisations** that follow (s₁ triangle = −W, s₁ bubble = +W):
- u₁^{22} = W(K on c, N′ on m, P) + W(R on c, P, P), triangles;
- u₁^{21} = −W(K, N′) − W(R, P), bubbles.

**Marked integrals.** The ε⁰ term of a marked triangle is the r = 1 Gaussian table of c135_integrals, with the weight τ_m (P′) or the weight 1 at τ_c = 1 and no subtraction (R). For a marked bubble it is the n = s term. These are closed forms in log2 and log3.

**Results:**
- **log(3/2) parts:** ∂_tΘ_t|_log = Q u₁^{22}|_log − u₁^{22}(Qx)|_log exactly on 30 ordered pairs: all except (f̂,f̂), on both families (`out/u1_logcheck.json`; two colour models, symmetrised).
  - u₁^{22}(Qx) = 0 on every pair.
  - Logs are present on the nine segment-1 pairs listed above. On segment 2 neither side has logs, as expected from Θ_{1,t′} being constant (ch6_0_3).
- **rational parts:** these need u₁^{21}. Its numerators are nonzero on (c,f̂), (f̂,c), (φ̄,φ̄), (φ̄,ψ̂), (ψ̂,φ̄), (φ̄,f̂), (f̂,φ̄) (`dbg_bubble.py`).
  - Integrated example: on (c^A, f̂_B) the marked bubbles with a c output integrate to zero, and the sole surviving output is λ̄.
    - The P′-mark bubble gives +3/2 and the R-cut bubble −1/4, times the same structure C_{ABE} × (one component of the total momentum) × λ̄^E.
    - So u₁^{21}(c^A f̂_B) = −(5/4) C_{AB}{}^E ∂_{+ȧ}λ̄_E^ȧ, up to the engine's index placement (`out/u21_c_fhat.txt`).
    - The twisted weight of u (zero) forces the derivative to be holomorphic.
  - With u₁^{21} included, the rational part still leaves a residual, e.g. (4/3)(t−1)ε(p₁,p₂) c c on (c,f̂). Part of it has the colour structure C₂δ(x,o₂)δ(y,o₁), which no graph through O produces.
  - Its source is the single-letter relation 0 = Q u₁^{11}Y − u₁^{11}QY − u₁^{21}(s₀^{(1)}Y), which holds because s₁ and the graphs through a single letter vanish (`single_letter.py` → `out/single_letter.json`):

    | letter Y | segment 1 (t): u₁^{21}(s₀^{(1)}Y) | segment 2 (t′) |
    |---|---|---|
    | c, φ̄ | 0 | 0 |
    | ψ̂ | ∝ (1−t)(W W̄)·F: the Yukawa bubble on the two φ̄ of s₀ψ̂ ∋ W̄φ̄φ̄ | 0 |
    | f̂ | ∝ C₂(𝔤)·(∂λ̄) with t-dependent rational coefficients | 0 |

    So u₁^{11} ≠ 0 on ψ̂ and f̂ along segment 1: the path transports these letters by a finite field normalisation, {J^loc_{1,t},·}. The ψ̂ case is the gauge dependence of the Yukawa wave-function normalisation; its image F lies in the acyclic sector, as in the W W̄ line of h^(2)Θ_{t,0}(φ̄,ψ̂).
  - J^loc_1 comes from the marked bulk two- and three-point graphs, which were not computed. The one-loop relation is therefore checked exactly on its log(3/2) part, and on the single-letter structure above.

## 4. Two loops on three-letter words

Engine: stage31/twoloop/graphs.py. All 7 planar diagrams of topologies.py, every field on every line, exact Q(i,√2). The extra line operators are in `marked_lines.py`, and the driver is `scan_marked.py`.

| kind | lines |
|---|---|
| S | cut −Δ on c, P_t elsewhere |
| Pp | cut on c, P′ on m (dt-coefficient sign +1, × −1 if P′ is applied before the cut) |
| R | P_dG on c, P_t elsewhere (dt-coefficient −1) |

Points:
- 'plane': all momenta in the holomorphic plane of stage31.
- 'planeD': external momenta on the plane; loop momenta = plane part + δ × an antiholomorphic vector, with δ symbolic.
- 'generic': generic rational 4D momenta.

Results (`out/summary.json`):

| scan | rows | result |
|---|---|---|
| marked, segment 1, fan, generic 4D (t = 3/11) | 25 | nonzero exactly for P′ on L3/L4 with cut on L0/L1/L2, and R on L3/L4; output (𝔣,𝔣). The pointwise value includes parts that vanish as ε→0. The [six nonzero P′ signs](../../stage60/prior36.json) in the pilot are reversed here after applying the family identity. [Recheck them](../../stage60/sign.py). Both nonzero R rows are unchanged. |
| marked, segment 1, planeD, fan | 25 | same 8 nonzero channels (R on L3 and R on L4 equal); all exactly linear in δ |
| marked, segment 1, planeD, bubble A, bubble B | 50 | all zero |
| marked, segment 2, planeD, fan, bubble A, bubble B | 75 | all zero |
| S, segment 1, plane, t symbolic, 3 words × 3 diagrams × 5 cuts | 45 | 33 nonzero, all 45 independent of t |
| S, segment 2, plane, t′ symbolic, same | 45 | 33 nonzero, all 45 independent of t′ |

The fan's lines are L0 = O–a0, L1 = O–a2 and L2 = O–a1 (spokes), and L3 = a0–a2 and L4 = a1–a2 (rails).

This scan omitted the four quartic topologies. For a marked two-loop graph with $E$ lines and $k$ Gaussian covariances the cutoff power is $E-1+1-4-k$. The four-line case with $k=0$ has power zero. For the three-curvature input the quartics vanish by the component calculation in [Stage 74](../../stage74/README.md). For general words [Stage 75 §2](../../stage75/README.md#2-quartic-check-by-integration) gives a nonzero quartic contribution $2\log(6/5)$ after stripping the common factors.

## 5. Gauge independence of the class of s₂

On the holomorphic plane, the S numerator of every diagram, cut and word is independent of t and of t′. The path parameter is a symbolic ring variable; the scans `Sseg1`, `Sseg2` cover diagrams 0–2 (fan, bubble A, bubble B) on tr(𝔣𝔣𝔣), tr(c𝔣𝔣) and tr(φ̄𝔣Ψ).

By the saddle lemma (stage31 §2.3), the projected (2,2) part of each graph is its plane numerator at the Kirchhoff saddle. The 3→2 class is therefore the same at every point of both segments: the fan formula of thm:q2-general holds along the whole path, not only at Q_std and Q_split. The bubbles keep their ε-factor and integrate to zero at every t (stage31 §6.4a).

## 6. Discrepancies with the author's text

**D1. eq:Pt-prime-homotopy (article_current/sec5_paqft_transfer.tex, thm:path).**
- Printed: [Q_BV+δ_susy, ∂_{P′_t}] = ∂_t(∂_{P_t}) − ∂_{R_t(ε)} + ∂_{R_t(L)}.
- All three terms on the right are contractions with the single kernel dG times a proper-time weight, and k²∫ℓe^{−ℓk²}dℓ = ∫e^{−ℓk²}dℓ + εe^{−εk²} − Le^{−Lk²}. So ∂_t∂_P, ∂_{R(ε)} and −∂_{R(L)} carry the same sign in every convention.
- The printed relative sign contradicts the proof's own integration by parts (εK_ε − LK_L + ∫K).
- Correct: [Q_BV+δ_susy, ∂_{P′_t}] = σ(∂_t∂_{P_t} + ∂_{R_t(ε)} − ∂_{R_t(L)}), where σ is fixed by the convention of eq:costello-QdP. Both engines show the same relative sign: marked_lines.py checks (a) and (c), and check_k2.
- The rewrite's kernel form (ch05: [Q+δ, P′_t] = ∂_tP_t + R_t(ε) − R_t(L)) is correct.

**D2. thm:path, "unique up to BV homotopy through graphs with a single P′_t-marked edge".**
- The transport of an operator also contains {J^loc_t,·}, from the local defect O′_u that the proof uses. This term is not a single-P′-marked graph through the operator, and it is nonzero already at one loop: Section 3 shows u₁^{11} ≠ 0 on ψ̂ and f̂ along Q_std → Q_mid.
- Suggested wording: "…through graphs with a single P′_t-marked edge or R_t(ε)-marked cut, together with the canonical transformation generated by the local defect O′_u".

**D3 (scope, SCORE D4).** "The s₀-exact part of s₂^std needs u₂ and the two-loop path graphs." By (★) that part is [s₀,U₂] + ∫[s_{1,t},u_{1,t}]. On three-letter words with BPS outputs it vanishes, so the s₀-exact part of s₂^std lives in the acyclic-sector outputs and on two-letter words. Both remain open (item 2 of "What remains open").

## 7. What was not done

1. The integrals of Section 4, i.e. the eight fan channels on tr(𝔣𝔣𝔣) along segment 1. Each needs Σ_{IJ}(A^{−1})_{IJ}ε^{ȧḃ}∂_{I+ȧ}C_{J,ḃ} as a polynomial in the plane loop coordinates. At about one engine run per coefficient that is about 48 runs (≈ 1 h) per channel, or ≈ 8 h, followed by a 4-dimensional exact or PSLQ integration. The proper-time power counting of the subregions of the marked graphs (where the dressing subtractions act) was not checked either; stage31 did it for the unmarked fan.
2. Marked graphs on the other three-letter words (tr(c𝔣𝔣), tr(φ̄𝔣Ψ), W̄ words).
3. u₂^{2→2} and the acyclic outputs of u₂ (D3).
4. J^loc_{1,t}, which is needed to close the rational one-loop relation.
5. The two-letter one-loop×one-loop term ∫u_{1,t}U₁(t) of T₂. It needs u₁ on non-BPS inputs (V₊, P_ac0F), which the engine supports, but it was not run.

## Files

| file | role |
|---|---|
| `marked_lines.py` | gauge-path pieces, P′/dG line operators in the two-loop engine, kernel identities → `out/marked_lines.json` |
| `scan_marked.py` | two-loop numerators S / Pp / R on three-letter words along both segments, points plane / planeD / generic → `out/scan_*.jsonl` |
| `guarded.sh`, `run_queue.sh` | memory guard (1.48 GB) and the queue (one heavy process at a time) |
| `assemble.py` | summary of the two-loop scans and one-loop checks → `out/summary.json` |
| `oneloop_u1.py` | C135 kernels of operators, Wick engine with marked kernels, marked triangle integrals, check (k2) |
| `oneloop_run.py` | Θ_t, u₁^{22}, u₁^{22}(Qx), calibration (k1) on one pair |
| `oneloop_bubbles.py` | marked 2→1 bubbles and their integrals, s₀^{(1)} on letters |
| `oneloop_check.py` | the full one-loop relation including the bubble terms (does not close: J^loc missing) |
| `logcheck.py` | the log(3/2) part of the one-loop relation on all pairs → `out/u1_logcheck.json` |
| `single_letter.py` | u₁^{21}(s₀^{(1)}Y) on the four BPS letters, both segments (forces u₁^{11} = {J^loc,·}) → `out/single_letter.json` |
| `calib_bubble.py`, `dbg_*.py` | calibration and diagnostics (bubble numerators, u₁^{21} values, s₀^{(1)} on c and φ̄) |
| `Ch7-1.tex` | LaTeX fragment in the article's style |

Run order:

```
python3 marked_lines.py
./run_queue.sh            # two-loop scans, ~2.5 h, one process at a time
python3 logcheck.py t --skip=fhat,fhat
python3 logcheck.py tp --skip=fhat,fhat
python3 single_letter.py
python3 assemble.py
```
(The (f̂,f̂) pair of the log check was stopped after 30 min on segment t; it is the one pair not covered.)

Python 3.13.2, sympy 1.14.0, no randomness (all sample points are fixed rationals in the scripts), no Mathematica.

Resources: see `out/*.time`. Peak 1.34 GB (fan, symbolic δ, segment 1).
- Marked scans: segment 2 1.10 GB; bubbles of segment 1 0.46 GB.
- S scans: 1.16 GB and 1.05 GB.
- Generic-point test: 1.28 GB.

One heavy process ran at a time, under a guard that kills at 1.48 GB and waits while free memory is below 25 %. The one-loop runs (≤ 80 MB) ran beside it.

**Stray writes, reported.** Before a path bug was fixed (the c135 star imports overwrite `HERE`), the one-loop
scripts wrote four JSON files into `stage36/ch6_0_3/out/`: `u1_t_c_fhat.json`, `u1check_t_c_fhat.json`,
`u1check_t_psihat_fhat.json` and `u1_t_phib_psihat.json`. They have been moved here, to `out/`.

The same scripts also re-saved `stage36/ch6_0_3/out/integral_cache.json` through `c135_integrals.save()`; its
modification time is 2026-12-02 08:11. That file is a cache of exact proper-time integrals keyed by monomial. Any
entries added are values computed by ch6_0_3's own code, so its scripts read it unchanged. No original copy was
available to restore it.

The scripts now use `out/integral_cache_c135.json`. No other file outside `stage36/ch7_1` was written.
