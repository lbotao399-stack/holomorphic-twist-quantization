# Stage 36 / ch6_0_3: audit items Ch6-0 and Ch6-3

This folder answers two items of `CLAUDE_CALCULATION_AUDIT_AND_HELP_REQUEST.md`, both about `article_current/sec4_diagrams.tex`:

- **Ch6-0**: audit the author's scripts `article_current/checks/{enumerate_konishi_open.py, verify_ch06_all_pairs.py}` and the Konishi section §6.1.
- **Ch6-3**: work out, graph by graph, the standard-gauge triangles on all BPS pairs, together with the explicit primitives h^(2)_{ac,0} Θ_{t,t'}.

Everything here comes from a new one-loop engine (`c135_*.py`). I wrote it from scratch in the article's Chapter 5 conventions (C135, canonical unshifted BV coordinates). It does not reuse any code from the stage23–35 engines, which work in C111.

## Verdicts

| item | verdict |
|---|---|
| Ch6-0 | **Corrected.** Every graph value S1–S4, the split weights, the t-scalings, the graph census and the Yukawa counterterm trio are confirmed. There are four discrepancies (D1–D4 below): the sign of eq:amp-S5-WWb, the gauge-line sign of H_Kon(t), the false identity q_{-a}q_+^a = +q², and the description of the 15 contractions. A fifth point (D5) is a finding about the script itself: the 16-pair check in `verify_ch06_all_pairs.py` executes no computation. |
| Ch6-3 | **Completed.** All 16 ordered pairs were computed graph by graph in Q_std, Q_mid and Q_split, and along both affine families QGF_{t,0} and QGF_{1,t'} (symbolic t and t'). The class equals eq:all-16-general exactly, with every absolute sign. The explicit primitives h^(2)Θ are given for all pairs. The weights agree graph by graph with stage35 (16/16 pairs). The pairing-sign question is settled: the author's live pairing is the correct one. One correction (D6): for (f̂,f̂) the raw split amplitude is not equal to its class, and it carries log(3/2). |

**Units.** All numbers below are in units of 1/(16π²), with the couplings g, W, W̄ stripped off, and L := log(3/2).

**Colour notation (engine output).** κ = δ. `C[a,b,c]` = C_abc (totally antisymmetric). `t[A,u,l]` = (t_A)^u_l. `W`, `Wb` are symmetric. The slot labels are:
- x and y: the indices of X and Y;
- o1 and o2: the outputs at I_1 (next to X) and at I_2;
- k: the internal index of line 2.

## Engine and validation (all exact; arithmetic in Q(i,√2), integrals in Q + Q log2 + Q log3)

- **Action.** `c135_action.py` writes out the cubic terms of eqs. L-vec, L-mat, L-pot and L-bv-xi at ξ₀ term by term: 38 vertex types, of which 36 are cubic and 2 quartic, with symbolic colour tensors. It also writes out the quadratic action S_free + S_susy.
- **Operators.** `c135_checks.py` runs 39 checks; all pass (`out/checks_operators.json`, 149 s, 60 MB):
  - Q_BV + δ_susy derived from the action by s x = {S₂, x} equals the printed eq:QBV-full + eq:dsusy-full on every letter.
  - For σ ∈ {0, 1/3, 1}: (QGF_cov(σ))² = 0 and [Q_BV, QGF_cov(σ)] = k². The commutator [δ_susy, QGF_cov(σ)] equals eq:dsusy-QGF-sigma.
  - The symplectic SDR of Theorem split holds: πι = 1, [Q_BV + δ_susy, P_ac0] = 1 − ιπ, P_ac0² = P_ac0 ι = π P_ac0 = 0.
  - Q_mid and Q_split are nilpotent, have [Q, ·] = k², and the commutators [Q_std, Q_mid] and [Q_mid, Q_split] vanish. 21 printed rows of eq:Qmid-chiral and eq:Qmid-vector are reproduced.
- **Propagator.** The propagator of a gauge-fixing operator is ⟨Φ₁(−k)Φ₂(k)⟩ = (−1)^{|Φ₁|+1} {conj Φ₂, Φ₂} [QGF Φ₁(−k)]_{conj Φ₂} D(k).
  - It reproduces the printed σ-gauge atlas: 49 entries at σ = 1, and the σ-dependent entries at σ = 0 and σ = 1/2.
  - It is graded symmetric.
  - It obeys ⟨(Q_BV+δ)(ab)⟩ = (−1)^{|a|}{a,b}(K_ε − K_L), with uniform constant +1, for Q_std, Q_mid, Q_split and both families with t and t' symbolic. This is [Q, ∂_P] = Δ_L − Δ_ε with Δ(ab) = (−1)^{|a|}{a,b}.
- **Graphs.** `c135_graphs.py` evaluates the one-loop master formula eq:s1-master-workflow:
  - The operator cut is −Wick({V1,O}_K̃ V2); the bulk cut is −Wick({V1,V2}_K̃ O).
  - Grassmann signs are computed on explicit ordered monomials, and the antibracket is {φ‡, φ} = +1.
  - The proper-time integrals (`c135_integrals.py`) are exact closed forms ∫_{[1,∞)²}[τ₂^j τ₃^k T^{−(j+k+2+r)}]^{τ_m=1}_{τ_m=0}. They reproduce the three master integrals of eq:three-master-uv-ints.
- **Colour.** Colour is symbolic. It is checked numerically in two models: su(2) with R = 2⊕2⊕1 and W = ε φ₁φ₂S, and su(2) with R = 3⊕3⊕3 and W = ε φ₁φ₂φ₃.
- **Negative controls.** Flipping the sign of a prediction fails the comparison. An unsymmetrised wrong colour order also fails.

## Answer to audit Ch6-0

### Confirmed

**What the author's scripts do.** Both run with exit code 0 (`out/ch6_0_audit.json`, part A).
- `enumerate_konishi_open.py` is a genuine enumeration.
  - Its 38 vertices match the engine's independent transcription exactly: the 36 cubic ones agree term for term, and the 2 quartic ones are V⁴ and φ̄VVφ.
  - Its propagator-support list (31 species pairs) equals the union of the engine's propagator supports along QGF_{t,0} and QGF_{1,t'}.
  - Its 15 contractions are **identical, one to one**, to the engine's 15 physical graphs on O_Kon along t: same cut line, same component of ψ̂, same vertices, same internal legs.

**Graph census and vertex claims.**
- No two-vertex cut bubble exists, and no gluon or quartic cut triangle exists on O_Kon.
- Every f_{++}^{(2)} bubble numerator vanishes component by component, for all 16 pairs, along both families (`bubbles_census.py`, with a positive control on φ̄φ).

**Spinor and bracket signs.**
- {F̄_K, F̄^{‡J}}₀ = −δ_K^J, and (Q_BV+δ_susy)ψ_+ = +i√2 F.
- The Fierz identity σ^μ_{aȧ}σ_{μ bḃ} = −2ε_ab ε_ȧḃ holds in Appendix A conventions, so the Gaussian-nullity identity (σ^μ)_{+ė₁}(σ_μ)_{+ė₂} = −2ε₊₊ε_{ė₁ė₂} = 0 is correct.

**Proper-time factors.**
- The measure factor 1/(16π²τ_tot²) is correct.
- The three masters 1/6, −log(3/2), −½log(3/2) − 1/12 are correct; I recomputed them with my own closed forms as well as running the author's sympy integrals.
- ∫d⁴q/(2π)⁴ q² D³ = −log(εμ²)/16π² is correct.

**Konishi graphs.**
- eq:amp-S1, S2, S3 and S4 are reproduced **exactly**, as the engine's s₁ graph G with A(Γ) = −J G (J odd). This holds per graph, including all p₁/p₂ distributions and log(3/2) constants.
- The split weights 1/9, 2/9, 1/3, 1/3 (eq:amp-split-four) and the t-dependences t(3−2t)/9, 2t²/9, t/3, t/3 (eq:amp-At) are reproduced exactly.
- The (1−t) scaling of the four Yukawa–BRST graphs and the (1−t)² scaling of the W W̄ graph (eq:amp-St) hold once both components of ψ̂ on the uncut line k₃ are summed and the c F̄ F̄‡ vertex is counted in Γ_{O,ψ+} for 0 < t < 1.
- Θ_split = −J s₁^split, with s₁^split(φ̄_Iψ̂^J) = +(i√2g²/64π²)(t_C)^K_I(t_E)^J_K ∂c∂c.
- The amplitudes are constant along t'.
- The class equals ¼K_hol in both colour models.

**Yukawa counterterm trio (eq:konishi-O-ct).**
- The algebraic cancellation s₀(O^CT) + {S^CT, O}₀ − (s₀O)^CT = 0 holds exactly, on both tensor structures.
- O^CT itself is confirmed by the engine. The uncut W W̄ Yukawa triangle has log(L/ε) coefficient −(1−t)²/(16π²) on W_ILM W̄^JMN ψ_+^L φ̄_N, which gives exactly the printed first line of eq:konishi-O-ct.
- S^CT|_{FF̄} and (s₀O)^CT were checked by hand. Both bubbles have log coefficient 1, and the two ⟨φφ̄⟩_t lines supply (1−t)². This gives the printed coefficients −(1−t)²/32π² and −i√2(1−t)²/16π²·(… + ½ …).

**Remaining Konishi items.**
- eq:konishi-brst-shift and the final (Q₀ + ħQ₁)(φ̄ψ₊) = … + ħ(i√2g²/16π²) tr λ̄λ̄ are correct.

### Discrepancies (label → correct statement)

**D1. eq:amp-S5-WWb, and the last line of eq:S14-finite-epsL (sign).**
- Correct values:
  - A(Γ^std_{O,WW̄}) = **−** J (i√2/16π²) log(3/2) W_ILM W̄^JMN F^L φ̄_N;
  - I_{ε,t}(Γ_{O,WW̄}) = **+**(1−t)² J i√2 WW̄ F φ̄ ∫ D D K̃.
- The W W̄ term of Θ_std,I^J flips sign with it.
- Cause: the proof places "+½W F φφ" at I₁, which is the −S rule, but "−½W̄ F̄ φ̄φ̄" at I₂, which is the S rule. With the same rule at both vertices the sign flips.
- How it was verified: the engine finds G_S5 = +i√2 L, matching the sign-flipped value only; a hand recomputation gives the same.

**D2. H_Kon(t) in prop:konishi(1) and eq:Theta-t-affine.**
- The printed primitive fails under either reading of J; this is tested exactly on two-site outputs.
- The correct primitive, with J odd as defined in eq:source-scale-L-def, is H_Kon,I^J(t) = J h_I^J(t), where
  - h = −(i√2g²/64π²)(1−t)(t_C)^K_I(t_E)^J_K[(½+L)(∂_{+ȧ}c^C)V_+^{ȧE} − (½−L)V_{+ȧ}^C(∂_+^ȧ c^E)] + (i√2/16π²)(1−t)² L W_ILM W̄^JMN P_ac0(F^L)φ̄_N.
- Compared with the printed H_Kon, the **gauge line changes sign**. The W W̄ line keeps its sign, because D1 flips as well.
- The proof's step "Q(JX) = J QX" loses the sign (−1)^{|J|}.
- h(t) coincides term by term with h^(2)_{ac,0}Θ_{t,0} (eq:ch63-h-kon).

**D3. Text above eq:konishi-O-ct (and Part II.2 of the request): "q_{−ȧ}q_+^ȧ = +q²" is false in Appendix A conventions.**
- Correct: q_{+ȧ}q_−^ȧ = +q² = −q_{−ȧ}q_+^ȧ, which is −∇² = ∂_{+ȧ}∂_−^ȧ on plane waves.
- With consistent orientation the propagators are ⟨ψ_−(−q)ψ̄_ȧ(q)⟩_t = −i(1−t)q_{−ȧ}D and ⟨ψ̄^ȧ(−q)ψ̂_+(q)⟩_t = **−**iq_+^ȧ D (the printed text has +iq_+^ȧ).
- The printed counterterms are nonetheless right: the two slips compensate.

**D4. The census claim "exactly 15 cut-triangle contractions: 4 Yukawa–BRST + 1 WW̄ in Q_std, plus 4 split BRST–BRST along t".**
- The listed parts add up to 9, not 15.
- Correct breakdown: the 15 are component graphs, with ψ_+ and −i√2F̄‡ of ψ̂ kept apart. They are 8 Yukawa–BRST, 1 W W̄ and 6 BRST–BRST graphs.
- 5 of them survive in Q_std; Q_std is unchanged.
- The four Yukawa–BRST graphs with an F̄‡ leg live only for 0 < t < 1 and are ∝ t(1−t).
- The 6 BRST–BRST components recombine into the 4 split graphs of eq:amp-split-four.

**D5 (about the script, not the article). `verify_ch06_all_pairs.py` does not check what it prints.**
- `verify_holomorphic_all_16_pairs` has 2 executable statements, both prints, and no assertion. Its "ALL 16 BPS pairs verified" is unconditional; all the work is in comments.
- `verify_colour_open_konishi` hard-codes the cut weights and the Q-images, then asserts only their algebraic consistency. So the J sign (D2) and the W W̄ sign (D1) are inputs, not checks.
- What the 16-pair check claims is nevertheless true: see Ch6-3.

**Not covered here:** the t'' contraction eq:amp-Atp (the t'' family is not implemented), and σ < 1 (that is item Ch6-1).

## Answer to audit Ch6-3

### Scope covered

The families are the article's gauge path, QGF_{t,0} = (1−t)Q_std + tQ_mid and QGF_{1,t'} = (1−t')Q_mid + t'Q_split, with t and t' symbolic. Their endpoints are Q_std, Q_mid and Q_split; general interior points of [0,1]² are not part of lem:gauges.

### Results

Checks run on all 16 ordered pairs (`ch6_3_allpairs.py` → `out/pairs/*.json`, `out/allpairs_summary.json`; 602 s, 88 MB):

- **No 1/ε.** No physical graph has a 1/ε part, once the Lorentz components of its lines are summed, and nothing anywhere has a 1/ε² part.
- **Polynomial degree.** Θ_{t,0} has degree ≤ 2 in t. Θ_{1,t'} has degree 0 in t' for every pair except (f̂,f̂), where it is affine.
- **Closure.** (Q_BV+δ)Θ = 0 on the two-site outputs.
- **Class = ¼K_hol.** (ιπ⊗ιπ)Θ_{t,t'} = ¼K_hol(X,Y) of eq:all-16-general, independent of t and t'. This holds with the **printed absolute signs**, in both colour models, with no log(3/2) in the class.
- **Homotopy identity.** Θ = (ιπ⊗ιπ)Θ + (Q_BV+δ) h^(2)_{ac,0}Θ holds exactly, unsymmetrised, as eq:two-leg-Theta-homotopy.
- **Zero pairs.** (c,c), (c,φ̄), (φ̄,c), (c,ψ̂) and (ψ̂,c) have no cut triangle at all. (φ̄,φ̄) has 4 order-gW graphs in Q_std, which sum to zero.
- **Graph counts.** Number of physical graphs, Q_std / along t / Q_split:

  | pair | Q_std | along t | Q_split |
  |---|---|---|---|
  | (c,f̂) | 11 | 20 | 3 |
  | (φ̄,ψ̂) | 5 | 15 | 6 |
  | (φ̄,f̂) | 14 | 38 | 7 |
  | (ψ̂,f̂) | 19 | 67 | 29 |
  | (ψ̂,ψ̂) | 6 | 24 | 20 |
  | (f̂,f̂) | 36 | 194 | 32 |

  The mirror pairs give the same counts.

**Per-graph weights** of every Q_std and Q_split triangle on every printed line of eq:all-16-general are in `out/graph_tables.md` (Markdown) and in `Ch6-3.tex` (tables tab:ch63-*). The weights in each column sum to 1 and the log(3/2) parts cancel. Example, (c^A, f̂_B) in Q_std on the line −4C^A_FC C^F_BE ∂c^C∂c^E:

| cut | lines O-I1 / I1-I2 / I2-O | vertices | weight |
|---|---|---|---|
| 1 | c-c‡ / c-D‡ / V-V | ccc‡, Vλ̄D‡ | 1/6 |
| 1 | c-c‡ / c-V‡ / V-V | ccc‡, VcV‡ | 1/6 |
| 2 | c-D‡ / D-D‡ / V-V | cDD‡, Vλ̄D‡ | 1/12 + L/2 |
| 2 | c-D‡ / V-V‡ / V-V | Vλ̄D‡, VcV‡ | 1/12 − L/2 |
| 2 | c-V‡ / V-V‡ / V-V | VcV‡, VcV‡ | 1/6 |
| 3 | c-D‡ / D-V / V‡-V | cDD‡, VcV‡ | 1/12 + L/2 |
| 3 | c-D‡ / D-V / λ₋-λ‡⁻ | cDD‡, λ̄Vλ | −1/12 − L/2 |
| 3 | c-D‡ / V-V / V‡-V | Vλ̄D‡, VcV‡ | 1/6 + L |
| 3 | c-D‡ / V-V / λ₋-λ‡⁻ | Vλ̄D‡, λ̄Vλ | −L |
| 3 | c-V‡ / V-V / V‡-V | VcV‡, VcV‡ | 1/12 + L/2 |
| 3 | c-V‡ / V-V / λ₋-λ‡⁻ | VcV‡, λ̄Vλ | 1/12 − L/2 |
| | | **sum** | **1** |

**Raw Q_std sums** (rendered covariantly; see `out/primitives_rendered.json`). For (c^A, f̂_B), with T = C^A_FC C^F_BE, at coincident points:

  Θ_std = −T[(½+L)∂_{+ȧ}c ∂_+^ȧ c + (L−½)(∂_{+ȧ}c)λ̄^ȧ + (½+L)λ̄^ȧ(∂_{+ȧ}c) − 4L λ̄_ȧλ̄^ȧ].

Its class is −T ∂c∂c, which is ¼K_hol.

**Explicit primitives h^(2)_{ac,0}Θ.** These are equations ch63-h-kon, -cf, -phif, -psif, -psipsi and -ff in `Ch6-3.tex`, written in the article's tensors and converted by hand from the engine rendering. Every term contains exactly one P_ac0 image: V_+ = −2P_ac0 λ̄, or P_ac0(F) = ⅓F̄‡ − (i√2/3)ψ_+. It multiplies a letter of the raw output: a BPS letter, or V_+ / λ^{‡−} for (f̂,f̂). Along QGF_{t,0} they vanish at t = 1 for every pair except (f̂,f̂).

**Along QGF_{1,t'}.** h^(2)Θ_{1,t'} = 0 for every pair except (f̂,f̂), where it is eq:ch63-h-ff-tp, affine in t'. It is continuous with the t-family at Q_mid: at t = 1 and at t' = 0 the coefficients are 1/54, (36L+49)/216 and (5−36L)/108.

**D6. Correction to prop:allentries(2), and to the "rational split gauge" wording around lem:simplex-sectors.**
- "(ιπ⊗ιπ)Θ_{t,t'} ≡ Θ_split" holds when Θ_split means the class ¼K_hol.
- The **raw** split amplitude of (f̂,f̂) is ¼K_hol + (Q_BV+δ)h^(2)Θ_{1,1}, with a non-zero primitive that contains log(3/2).
- Independent confirmation: stage35 also finds raw_has_log32 = True in the GS cut-2 graphs V–V‡ and λ₊–λ₊‡ of (f̂,f̂).
- These graphs use the contact propagator k²P_ac0, whose numerator is not holomorphic, so they lie outside the hypothesis of lem:simplex-sectors(2).
- Also, Θ_{1,t'}(f̂,f̂) is affine in t', not constant. All other pairs are constant along t' and raw = class at Q_split.

### Pairing-sign question (`pairing_sign.py` → `out/pairing_sign.json`)

I evaluated eq:hol-triangle-simplex on s₀ of eq:bv-completed-q-action for all 16 pairs, with four combinations of pairing and Leibniz rule, and compared each with the 4D classes from the literal action:

| pairing | right derivative on slot 1, left on slot 2 (author's rule) | transposed rule |
|---|---|---|
| author's live text: {c^M, f̂_N} = +4δ = −{f̂_N, c^M}, {ψ̂^M, φ̄_N} = +i√2δ = −{φ̄_N, ψ̂^M} | **16/16 correct** | wrong on 7 pairs |
| our earlier ch06 (opposite) | wrong on all 10 nonzero pairs | wrong on 5 pairs |

So, from the Chapter 5 action, the author's live pairing is correct together with the author's Leibniz rule. eq:all-16-general's absolute signs are consistent with it; the engine confirms them directly in C135.

### Reconciliation

**With stage35/ch06_explicit** (C111 engine; `reconcile_stage35.py` → `out/reconcile_stage35.json`):
- **16/16 pairs agree graph by graph** (160 non-empty mapped graph rows), in both G0 = Q_std and GS = Q_split, including every log(3/2) constant.
- How C111 maps:
  - Weights are ratios class/line, so the C111 rule g ↦ −g on odd-g terms never changes a weight. It flips whole lines only, namely the gW̄ lines of (ψ̂,f̂), (f̂,ψ̂), (ψ̂,ψ̂) and the gW graphs.
  - Our unshifted ghost lines c–V‡ and c–D‡ correspond to stage35's slice-shifted c–c′ (eq:Psi-t-shifts), and are summed accordingly.
  - stage35 does not split graphs by vertex, so our graphs with the same lines are summed.

**With stage24/report/paths_amplitudes.tex** (the Konishi kernel split into line pieces H and X, in C111):
- The four X-piece entries match exactly once stage24's momentum symbols are identified as b_{+ȧ} = i p1_{+ȧ} and c_{+ȧ} = i p2_{+ȧ}. These are cut 1, the two cut-2 channels and cut 3. For example, cut 1: −√2(2b+c)/12 + (√2/2)c ℓ ↔ our −(√2i/6)p1 − (√2i/12)p2 + (√2i/2)L p2 on c(p1)λ̄_{−̇}(p2).
- Summing the pieces gives our Γ_{O,φ̄}, Γ_{QME,φ}, Γ_{QME,ψ̄} and Γ_{O,ψ+}.
- The H-piece c(p1)c(p2) entries ±(√2i/12)(b∧c) cancel pairwise.
- The y ȳ entry corresponds to S5. Its sign was not compared, because the colour normalisation of the adjoint W = y tr φ³/3 in that engine was not reconstructed. D1 rests on the C135 engine and on the hand computation.

## Files

| file | role |
|---|---|
| `c135_core.py` | Q(i,√2) numbers, polynomials, σ / ε / S_L, letters, antibracket |
| `c135_action.py` | literal action terms, derived Q, printed QGF(σ), ι, π, P_ac0, Q_mid, Q_split, families, propagator, BPS letters |
| `c135_checks.py` | operator and propagator validation (39 checks) → `out/checks_operators.json` |
| `c135_integrals.py` | exact proper-time tables (cached in `out/integral_cache.json`) |
| `c135_graphs.py` | cut-triangle engine (master formula, Grassmann signs, symbolic colour) |
| `c135_twosite.py` | two-site Q, ιπ⊗ιπ, h^(2), symmetrisation, numeric colour, eq:all-16-general lines |
| `c135_bubbles.py`, `bubbles_census.py` | 2→1 and f_{++}^{(2)} bubbles → `out/bubbles_census.json` |
| `ch6_0_audit.py` | Ch6-0 audit → `out/ch6_0_audit.json` |
| `ch6_3_allpairs.py` | Ch6-3, all 16 pairs × 2 families → `out/pairs/*.json`, `out/allpairs_summary.json` |
| `pairing_sign.py` | pairing-sign test → `out/pairing_sign.json` |
| `reconcile_stage35.py` | graph-by-graph comparison with stage35 → `out/reconcile_stage35.json` |
| `render.py`, `render_primitives.py` | covariant bispinor rendering → `out/primitives_rendered.json` |
| `make_tables.py`, `write_tex.py` | `out/graph_tables.md`, `Ch6-3.tex` |
| `Ch6-0.tex`, `Ch6-3.tex` | LaTeX fragments in the article's style; both compile with the article preamble (0 errors, 0 overfull boxes) |

**Run order:** `c135_checks.py`, `ch6_0_audit.py`, `ch6_3_allpairs.py`, `pairing_sign.py`, `reconcile_stage35.py`, `bubbles_census.py`, `render_primitives.py`, `make_tables.py`, `write_tex.py`.

The scripts use Python 3.13.2 and sympy 1.14.0. No randomness is used.

## Resources

- One process at a time, each measured with `/usr/bin/time -l` (`out/*.time`).
- Peak resident memory: **88 MB**, in the 16-pair run (602 s). Every other run stayed ≤ 80 MB.
- No Mathematica was used.
