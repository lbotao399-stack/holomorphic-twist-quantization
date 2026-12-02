# Stage 33 / checks / oneloop_product: the one-loop collision term of A K is s-exact

This directory runs the check proposed in `stage33/ring.tex`, Example `ring:ex-check`. The inputs are Proposition
`ring:prop-one-loop` and Theorem `ring:thm-marked`(4):

    Phi_2^(1)(A,B) := s_1(AB) - (s_1 A) B - (-1)^|A| A s_1 B = - s {A,B}^(1),gamma     (A, B s-closed)

**Setting.** The theory is N=1 SYM with one adjoint chiral multiplet at W = Wbar = 0, with Costello's heat kernel and
weight exp(-S/hbar). The gauges are the standard gauge G0 and the split gauge GS = Pi G0 Pi + q^2 h.

**Operators.**

    A = kappa^{XY} phibar_X phibar_Y,    K = phibar_I psihat_+^I   (Konishi Q_+-descendant)

Both are s-closed at Wbar = 0. The completed letter is psihat_+ = psi_+ - i sqrt2 Fbar^dd(article), which is the
engine's `be` letter.

All numbers are exact. The only constant kept symbolic is i sqrt2 g^n/16pi^2.

## Verdict

**(a) Yes.** Phi_2^(1)(A,K) is s-exact at order g^2, in both gauges, for SU(2) and SU(3). The proof is exact linear
algebra over Q on the complete space of candidate primitives. Consequently

    d_1[AK] = [A] d_1[K]   in BPS_1,   d_1[A] = 0 (s_1 A = 0 identically).

Here d_1[K_art] = + i sqrt2 g^2/16pi^2 T(adj) kappa_AB lbar_a^A lbar^{aB}. This reproduces eq:konishi-norm exactly,
with T(adj) = 2N relative to kappa = -tr.

**(b) Yes.** The primitive agrees with the prediction of ring.tex **exactly, with the printed coefficient and sign**.
The LLC structure alone solves the equation, and the coefficient comes out as

    pi{A,K}^(1),gamma = + i sqrt2 (g/32pi^2) C^Y_{EX} (d_{+a} c^E)(d_+^a gamma^X) gamma_Y      (article c, C111)
    {A,K}^(1),gamma   = - i sqrt2 (g/16pi^2) C^Y_{EX} lbar_a^E (nabla_+^a phibar)^X phibar_Y   (mod s-closed)

The derivation is done in the article's conventions, from two independent sources:

- the engine's graphs in G0 and in GS;
- the article's printed kernel eq:all-16-general.

Neither source uses the LLC transcription. On the whole three-letter space this solution is unique up to
ker(s|V3). The transport term K_{T^(1)}(A,K) of eq. ring:eq-check vanishes at the class level in the standard gauge.
There is no discrepancy.

## What was computed

### Collision term

The one-loop s_1 on a word is a sum over letter pairs (two-site part) plus single-letter terms (Stage 31 proof). So
Phi_2^(1)(A,K) is the sum of two-site kernels on the cross pairs, with open colour indices:

- (phibar in A, phibar in K);
- (phibar in A, psihat in K).

It is computed from the single attachment X(k1) Y(-k3) with open gl(N) colour components, at order g^2 and order g.
The graphs are:

- the triangle, with K_eps on each of its three lines in turn;
- the quartic bubbles;
- the 2->1 bubble.

Every field runs on every line and leg. This includes:

- gauge exchange;
- the D line (the D-term contact);
- Yukawa vertices;
- BRST vertices;
- the V-D mixing of G0.

### Colour structure

Each cubic vertex is tr(A[B,C]). So the single attachment carries the single colour structure

    D = tr([Z, X~][W, Y~])

Here X~, Y~ are the trace duals of the input components and Z, W are the outputs at p1 (adjacent to X) and p2.
The local operator follows by polarization, with no symmetry factor for triangles. With polarizations P, Q of the
two letters:

    s_1( tr(X P) tr(Y Q) )|_{X,Y}  =  sum_{E,E'} kappa_{EE'}(d, d) tr([E, P][E', Q])

In particular:

    Phi_2(A_eng, K_eng) = 2 sum kappa tr([E, phibar][E', phibar])
    s_1 K_eng = -2N sum kappa tr(E E')    (sl(N))

### Engine results (Part E of `analysis.py`)

| check | result |
|---|---|
| E1 colour factorization: kernel(config) = D(config) x kernel(B) | holds in all parts (raw rational, raw log(3/2), 1/eps, class) and both gauges. Tested on 6 configurations (gl(2): D = -2, 1, 0 with crossed = -2, 1, 0; gl(3): D = -1, 1, 0). The crossed structure has coefficient 0. |
| (phibar, phibar) cross kernel | **identically zero**: raw numerators, open indices, both gauges, all configurations. Hence s_1 A = 0. Reason: a phibar line ends on phi, and no W = 0 vertex carries two phi's or a ghost partner. |
| quartic bubbles, 2->1 bubble on (phibar, Psi) | zero (finite and 1/eps parts). The 2->1 term would vanish anyway after contraction, since f_{XWE} phibar^X phibar^W = 0. |
| 1/eps | none |
| E2: the open kernel reproduces the independent traced Stage 31 run `stage31/oneloop/out/op_g_be_gauge.json` | exact: traced = (-2N tr ZW + 2 trZ trW)(single + swapped), all 4 terms, rational and log(3/2) |
| E3: transport G0 -> GS on the open kernel | Delta = raw(G0) - raw(GS) has 5 rational and 4 log(3/2) terms. Q_lin Delta = 0, the class of Delta is 0, and Delta = Q_lin U with U = h2 Delta, whose fields are V_mu c; U is in `out/analysis.json`. All log(3/2) terms are in U. |
| E4: class | class(G0) = class(GS) = raw(GS). The only output is c(p1) c(p2). |
| E5: split gauge, chain level | raw(GS) = iota(holomorphic class) **exactly**, with no anti-holomorphic remainder |

The open kernel, per unit D, with s_1(O) = -(eta coefficient), in units of g^2/16pi^2 and with b, c the leg momenta:

    s_1(phibar_ij Psi_kl) = kappa tr([c', E_ji][c'', E_lk]),
    kappa = (sqrt2 i/4) g^2 (b_{+1} c_{+2} - b_{+2} c_{+1})

As a local operator (bp_a <-> -i d_{+a}, engine ghost c_eng, units 1/16pi^2):

    pi Phi_2^(1)(A,K) = -(i sqrt2 g^2/2) tr([d_{+a} c, phibar][d_+^a c, phibar])
                      = +(2 i sqrt2 g^2/16pi^2) kappa_{YZ} C^Y_{EX} C^Z_{FW} lbar_a^E lbar^{aF} phibar^X phibar^W
                        (physical letters, mod im s_0)

This is single-trace, in lbar lbar phibar phibar, and symmetric in (E,F), as ring.tex states. In GS this identity
holds for the raw output at order g^2, with c the ghost field itself.

### Twisted results (Part T, explicit sl(2) and sl(3))

Here gamma = phibar, and the basis is E_ij, H_k. The candidate space V3 contains every single-trace word in one c and
two gamma with d_{+1} d_{+2} distributed. By the grading argument below, this is the complete space of primitives.
Its dimension is 4 for SU(2) and 9 for SU(3).

| check | SU(2) | SU(3) |
|---|---|---|
| T1 pi Phi_2 equals the closed form above | yes (11 monomials) | yes (158) |
| T2 engine pi Phi_2 equals the article's eq:all-16-general for every colour component (vol R_1 = 1/2) | yes | yes |
| T3 d_1[K_art] = +i sqrt2 g^2/16pi^2 T(adj) kappa lbar lbar (eq:konishi-norm) | yes, T(adj) = 4 | yes, T(adj) = 6 |
| T4 s x = pi Phi_2 solvable in V3 | **yes** | **yes** |
| rank of s on V3 / dim ker(s on V3) | 3 / 1 | 6 / 3 |
| dimension of ker that is s(two-letter words tr(d gamma d gamma)) | 1 (so ker = exact) | 1 (2 further closed classes, d-symbol type) |
| T5 s(pred) + pi Phi_2 = 0 for the ring.tex primitive | **yes** | **yes** |
| T5 the LLC structure tr(gamma[d_a c, d^a gamma]) alone solves it; coefficient alpha | yes, alpha = -1/2 | yes, alpha = -1/2 |

The coefficient alpha is quoted in units of sqrt2 i g/16pi^2 with the engine's c. It equals -i sqrt2 g/32pi^2 for
c_eng, which is **+ i sqrt2 g/32pi^2 for c_art**: the ring.tex bracket. The general solution is the LLC triangle plus
ker(s|V3).

**Why V3 is complete.** At order g, s on letters adds exactly one c. An odd primitive of AK's quantum numbers then has:

- fixed flavour charge -2;
- the twisted weights Delta + j_3 and R + 2 Delta, which s preserves;
- one c and two gamma's (3 letters, order g).

The other options are excluded:

- 4-letter words such as gamma^3 beta or c gamma^2 b are at the wrong order;
- words with beta or b map to words with beta or b, so they cannot reach c c gamma gamma.

## Chain-level statement

**Split gauge.** In GS, at order g^2,

    Phi_2^GS(A,K) = s( g iota x ),   iota x = -(i sqrt2/2)(g/16pi^2) tr(phibar [d_{+a} c, d_+^a phibar])

This is an exact identity on the raw fields. It holds because raw(GS) = iota(class) (E5), s phibar = -g[c, phibar]
and s c = -g c c exactly, and M c = M phibar = 0.

**Standard gauge.** In G0,

    Phi_2^G0 = Phi_2^GS + M(U'),   U' = 2 tr-contraction of U (E3)

So Phi_2^G0 = s(g iota x + U') + O(g^3). The U' piece is the four-field Koszul bracket of the one-loop transport. It
is invisible after pi_infinity, so it does not change the class-level primitive.

The ring.tex term K_{T^(1)}(A,K) (its three-letter part) would need cross 2->1 graphs. These vanish here:

- (phibar, phibar): there is no vertex;
- (phibar, Psi): the 2->1 bubble is zero, and its colour factor f_{XWE} phibar^X phibar^W vanishes anyway.

So eq. ring:eq-check holds with right side 0 in both gauges.

## Sign and normalization questions, and how each was settled

1. **Source normalization (konishisign).** The engine operators are matrix traces, so tr(XY) = -X_I Y^I (kappa = -tr).
   Hence A_eng = -A_art and K_eng = -K_art. Phi_2 and {A,K} are bilinear, so they are unaffected. d_1[K] is linear,
   so it flips sign. With this flip, T3 gives exactly the article's +i sqrt2 g^2/16pi^2. This agrees with
   `stage31/konishisign`.
2. **Weight and vertex signs.** I used `ol_engine.propagate` (article d_P, exp(-S/hbar)) and the Stage 31 rule
   s_1 = -(MK.triangle). For odd O, s_1(O) = -(eta coefficient), with eta last. This was validated by reproducing the
   independent traced run `op_g_be_gauge` exactly (E2).
3. **Matrix dictionary.** Engine matrices are the article's anti-Hermitian matrices X^A T_A, with T_A = i t_A,
   [T_B, T_C] = -C^A_BC T_A and kappa = -tr. Settled by:
   - the matter connection: engine nabla = d + g[V, .], which is eq:sum-cov in matrix form;
   - the Yukawa: engine -sqrt2 g tr(psibar[lbar, phi]) is the article's +i sqrt2 g psibar t lbar phi;
   - the BRST variations in item 4;
   - T2, which matches the article's kernel in index form for all colour components.

   Hence tr(phibar[lbar, nabla phibar]) = C^Y_{EX} lbar^E (nabla phibar)^X phibar_Y.
4. **Ghost sign (C111).** `conventions.py` reads from the engine:
   - M V_{+a} = d_{+a} c - 2 lbar_a;
   - s c = -g c c;
   - s phibar = -g[c, phibar];
   - Pi(lbar_a) = 1/2 d_{+a} c.

   The article has s V = -nabla c and s c = g c c in matrix form. So c_eng = -c_art, and lbar = 1/2 d c_eng =
   -1/2 d c_art, which is the C111 dictionary.
5. **Spinor contraction.** X_a Y^a = X_{+dot} Y_{-dot} - X_{-dot} Y_{+dot}, with eps^{+dot -dot} = +1. Engine index 1
   is +dot: bp1 = sigma^mu_{+ +dot} b_mu, and k_{+ +dot} = b0 + i b3, matching Appendix A.
6. **Momenta and derivatives.** A field at momentum p means e^{ipx}, so bp_a <-> -i d_{+a} on that leg.
7. **kappa normalization.** The prediction is kappa-covariant (natural index positions; A carries kappa^{-1}). So
   kappa = -tr loses nothing. T(adj) is computed in the same normalization: 2N.
8. **Weights.** vol R_1 = 1/2. The single attachment gives triangle weight 1 plus the polarization partner, and bubble
   weight 1.

## Files and runs

| file | content |
|---|---|
| `conventions.py` -> `out/conventions.json` | engine projector, free differential and order-g BRST action on c and phibar |
| `kernels.py X Y CONFIG` -> `out/kern_<X>_<Y>_<CONFIG>.json` | open-colour single-attachment kernels, triangle and bubbles, G0 and GS |
| `run_kernels.sh` | driver, one engine process at a time |
| `twisted.py` | exact Grassmann polynomials with explicit sl(N) colour, the twisted s, and a rational linear solver |
| `analysis.py` -> `out/analysis.json` | Parts E and T above, with assertions |

The kernel runs, in order:

```
./run_kernels.sh g,be,A g,be,B g,be,C g,be,D3 g,be,E3 g,be,F3 g,g,A g,g,B g,g,C g,g,D3 be,g,A be,g,B
python3 conventions.py
python3 analysis.py
```

**Resources.** Every run used at most 86 MB peak RSS and 16 to 27 s, with one process at a time. analysis.py takes
4 s and 76 MB. The `out/*.time` files hold the `/usr/bin/time -l` records.

**Not done.** The optional N=4 pair A = tr(phibar_1 phibar_2), D = tr(phibar_3 psihat_+^2), and the chain-level
associator, were not run. The order-g^3 (covariant-completion) part of Phi_2 is also out of scope; the statement is
at order g^2.
