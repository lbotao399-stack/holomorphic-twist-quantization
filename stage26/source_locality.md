# Arbitrary finite local insertions: source renormalization without a preserved jet sector

## Result and domain

This note addresses **A3 only**. It removes the requirement in Stage 22's finite-source realization that one first find a finite-dimensional operator sector preserved by every comparison map. It does not assert cancellation of arbitrary source graphs (B4), the relative-BRST hypotheses (B1), or absence of anomalies for additional global currents (A4).

Use the manuscript's original fields and antifields and its fixed local subtraction prescription. An input operator is a polynomial in finitely many spacetime jets. At each coefficient of the formal couplings and of `hbar`, allow a finite sum of such operators. Complete in the formal parameters, **not in derivative order at a fixed coefficient**. Different coefficients may have arbitrarily large finite derivative orders. Arbitrary real derivatives are allowed on the physical side. The direct holomorphic finiteness statement continues to apply to holomorphic derivatives as in Stage 22.

**Theorem.** For every finite collection of these operators, every finite source order, and every perturbative order, the original physical source graphs have local counterterms and compatible effective families. The construction is natural when sources are added, set to zero, or linearly combined, provided the same subtraction prescription is used. Consequently it defines renormalized insertions on the entire coefficientwise finite-jet space. Its source-linear Ward differential and its local dressing, gauge-family and shrinking-kernel comparison coefficients act on that space without requiring a finite preserved sector. The local source adaptation of Stage 22 is well defined there at every order.

The existence of the bulk quantum master equation is the already accepted A1 input. An arbitrary insertion need not be a cocycle. Its actual quantum differential is retained, together with higher-source contact operations. In particular, the theorem does not turn arbitrary prescribed source couplings into anomaly-free deformations with zero source differential.

## 1. Applying the local renormalization theorem to sources

Keep `J_a` and `O_a` as in Stage 22. At source order at most `r`, work over

\[
\mathbb A_r=\mathbb C[J_1,\ldots,J_k]/(J_1,\ldots,J_k)^{r+1},
\]

with the graded-commutative signs dictated by the parity of each insertion. Each source also has its compactly supported smooth test function. The input is

\[
 I+\sum_a\int d^4x\,J_a(x)\mathcal O_a(x).
\]

Modulo the maximal ideal of this source algebra and `hbar`, it is the same cubic-and-higher bulk interaction as before. Sources of field arity zero, one, or two therefore satisfy exactly the nilpotent-base hypothesis of the manuscript's Theorem `thm:ct` (Costello, Chapter 2; Costello–Gwilliam, Volume 2, §7.2). No new propagator or kinetic inverse is introduced for a source. The theorem supplies its singular counterterms and renormalized effective family. Differentiating in the sources gives operator insertions and multiple-insertion contact terms.

Here is the graph finiteness argument which makes that application legitimate even for arbitrary source valences. Let `E` and `V` retain their graph meanings, let `V_bulk` count classical bulk vertices, and let `m_a` be the field valence of the `a`th source vertex. For a connected graph with `m` uncontracted field legs and `r` source vertices,

\[
 2E+m\geq 3V_{\mathrm{bulk}}+\sum_{a=1}^{r}m_a,
 \qquad
 \ell=E-V_{\mathrm{bulk}}-r+1,
\]

and hence

\[
 V_{\mathrm{bulk}}
 \leq 2\ell+m-2+\sum_{a=1}^{r}(2-m_a).
\]

At fixed loop order, field arity and source coefficient this is a finite bound. Counterterm vertices of positive loop order are handled by induction: their number is bounded by the total loop order and the source order; their finite derivative orders were fixed at earlier induction stages. Quadratic counterterm vertices cannot produce an infinite graph family at fixed loop order. Formal mass or coupling insertions are also bounded by their fixed formal degree. Thus every coefficient uses finitely many graphs with finitely many derivatives.

There is no implicit completion in field arity here. In this manuscript every classical interacting vertex has positive formal gauge, superpotential, or mass-coupling degree. At fixed total formal coupling degree its number is bounded. Each source input is polynomial, and the already constructed counterterm coefficients are polynomial by induction. Their total number of field legs bounds `m` as well. This supplies a finite maximum of the preceding graph bound for the actual coefficient of an input operator.

For each such graph, the usual heat-kernel expansion has a finite lowest cutoff power and finite logarithm degree at the chosen coefficient. The local renormalization theorem applies to the actual vertices, including source derivatives. There is no hypothesis that the input and output operators belong to the same preselected finite-dimensional space.

## 2. Naturality, including source contact terms

Fix one scalar singular-part operation once and for all, before choosing a source list. Extend it linearly over every `A_r`. In the recursive counterterm construction a coefficient is obtained using only finite sums, multiplication of source labels, the scalar singular-part operation, and contractions of field legs. Each operation commutes with a map of source algebras. By induction, the counterterms and the effective action commute with every source map.

In particular, adding a source and then setting it to zero recovers the old answer **with the same finite prescription**. Passing from `A_(r+1)` to `A_r` recovers the answer through source order `r`. Linear combinations are treated by polarization, with the same Koszul signs as the original graph expansion. This gives a compatible construction on all finite source lists and all source orders. No limit in the number of jets is interchanged with a cutoff limit.

Higher-source counterterms are part of this construction. At separated supports they give the ordinary factorization operations; at coincident supports their local counterterms must be retained. A claim about source-linear operator mixing alone would not establish this paragraph.

## 3. Explicit locality bound for the comparison coefficients

For a connected graph made of the manuscript's shrinking contact kernels `H_epsilon=(h tensor 1)K_epsilon`, use `d,p,q,N` exactly as in the Stage 22 shrinking-kernel lemma: `d` counts derivatives on internal kernels, and the chosen counterterm coefficient is `epsilon^(-p)(log epsilon)^q`. The constant matrix `h` affects only the finite-dimensional tensor contraction. In relative coordinates, the Taylor remainder after degree `N` is bounded by

\[
 C_\Phi\,
 \varepsilon^{(N+1)/2-2(E-V+1)-d/2-p}
 (1+|\log\varepsilon|)^q.
\]

The explicit sufficient bound is

\[
 \boxed{N+1>4(E-V+1)+d+2p.}
\]

Every coefficient in the finite part is therefore a finite diagonal jet. Section 1 makes the maximum of these finitely many bounds finite for each input and perturbative coefficient. The derivative bound can increase as the input derivative order increases; the theorem needs no uniform bound over all inputs.

The dressing remainder has the Stage 22 bound

\[
 \frac{\varepsilon^{N+2}}{(N+2)!}
 \left\|D^{N+1}\delta Q^{\mathrm{GF}}_{\mathrm{std}}\Phi\right\|_{C^k}.
\]

Choose `N` past the finite pole order of the specific graph coefficient. This proves locality after dressing on the same coefficientwise finite-jet space. The gauge family uses a compact interval and polynomial finite-order gauge-fixing operators; its marked kernel is a constant-coefficient differential operator times `t K_t`. Apply the same source-valued local renormalization theorem. The derivative order of each finite graph coefficient is bounded uniformly on the interval. Integrating its scalar coefficients in the family parameter preserves spacetime locality.

For Ward-compatible gauge transport, the source-linear obstruction pair obeys the Stage 22 identities

\[
 (s+d_{\mathbb A})O_t=0,\qquad
 \partial_tO_t=(s+d_{\mathbb A})O'_t,\qquad O_0=0.
\]

The local primitive is the existing `integral_0^t O'_u du`. The preceding uniform finite-order bound proves its locality without a preserved finite sector. This uses the induced source differential, including its actual operator variation; it does not set that variation to zero.

## 4. Local operator maps and the recursive inverse

Apply the local reconstruction theorem to the compatible effective source family; finite-part extraction alone is not the reconstruction step. Its uniqueness and the naturality in §2 imply that source differentiation gives local maps on finite-jet input operators. Their coefficientwise compositions remain local: a finite-order differential operator composed with another finite-order differential operator has finite order, and the graph-count bound gives finitely many summands for each fixed coefficient.

Keep the already defined classical section `pi_infinity^*` and transfer coefficients `T_twist^(k)`. The original recursion is

\[
 Z_0=1,\qquad
 Z_n\mathcal O
 =-\pi_\infty^*\sum_{k=1}^{n}
 \mathcal T_{\mathrm{twist}}^{(k)}Z_{n-k}\mathcal O.
\]

Induction on `n`, and on the fixed formal coupling coefficient inside it, proves that every term is a finite-jet local operator. The induction takes place in the full input space; it never discards a mixing partner outside a finite list. The same coefficient computation as Stage 22 gives

\[
 \mathcal T_{\mathrm{twist},\hbar}
 \left(1+\sum_{n\geq1}\hbar^nZ_n\right)
 =\iota_\infty^*.
\]

The source action is changed by the explicit local terms `sum_(n,a) hbar^n integral J_a Z_n O_a`. Substitution into the already constructed higher-source coefficients transports their contact terms as well. All coefficients are finite sums by §1. This proves the adaptation on the entire coefficientwise finite-jet domain.

The physical source Ward differential is obtained by the local action principle from the bulk QME. Its square is zero on the corresponding renormalized insertion complex. A nonclosed insertion is handled by the two-source construction in Stage 22, or by the ordinary-data construction in Stage 23 before differentiating the Ward identity. Gauge-relative conditions still require the separate relative-BRST comparison; that condition has not been inferred from analytic locality.

## 5. Exact, nonzero contact calculations

`source_contact_jets.py` evaluates the scalar analytic part of shrinking-kernel graphs with arbitrary external jets; it does not fit a coefficient to a cohomological target. For the convention

\[
 K_\varepsilon(x)=(4\pi\varepsilon)^{-2}
 \exp\!\left(-\frac{|x|^2}{4\varepsilon}\right),
\]

let the matrix `L_Gamma` be the reduced graph Laplacian obtained by fixing one vertex at the origin. Its entries count the actual edges, with multiplicity. For a connected graph and independent formal Fourier variables `p_v` at every remaining vertex, direct completion of the square gives

\[
 \int\prod_{e\in E}K_\varepsilon(x_{h(e)}-x_{t(e)})
       \exp\!\left(\sum_{v>0}p_v\cdot x_v\right)
       \prod_{v>0}d^4x_v
 =\frac{
 \exp\!\left(\varepsilon\sum_{v,w>0}(L_\Gamma^{-1})_{vw}
                       p_v\cdot p_w\right)}
 {(4\pi\varepsilon)^{2(E-V+1)}(\det L_\Gamma)^2}.
\]

This is an identity of formal jet-generating series; the test-field proof uses the compact-support Taylor remainder of §3. Derivatives in the `p_v` generate every external jet. Derivatives on heat edges are integrated by the Gaussian moment rule or integration by parts before taking the finite part. No external field is removed.

For two vertices joined by two edges, integration in four relative coordinates gives

\[
 \int K_\varepsilon(x)^2 e^{p\cdot x}\,d^4x
 =\frac{e^{\varepsilon p^2/2}}{64\pi^2\varepsilon^2},
 \qquad
 [\varepsilon^0]\int K_\varepsilon(x)^2 e^{p\cdot x}\,d^4x
 =\frac{(p^2)^2}{512\pi^2}.
\]

For the triangle, `L_Gamma=[[2,-1],[-1,2]]`. Thus

\[
 \int K_\varepsilon(x)K_\varepsilon(y)K_\varepsilon(x-y)
       e^{p\cdot x+q\cdot y}\,d^4x\,d^4y
 =\frac{\exp\!\left[\frac{2\varepsilon}{3}
                      (p^2+p\cdot q+q^2)\right]}
 {144\pi^2\varepsilon^2},
\]

\[
 [\varepsilon^0]\int K_\varepsilon(x)K_\varepsilon(y)K_\varepsilon(x-y)
       e^{p\cdot x+q\cdot y}\,d^4x\,d^4y
 =\frac{(p^2+p\cdot q+q^2)^2}{648\pi^2}.
\]

These nonzero fourth-jet local terms show why a source computation cannot be replaced by deleting contact graphs. The script independently checks completion of the square by exact elimination and checks moments by Wick recursion, including mixed vertex jets, differentiated-edge identities, and connected multigraphs. The analytic proof establishes all finite jet orders; finite checks validate its coefficients and normalization.

## Boundary and scoring

Proposed A3 change: **2/3 to 3/3**, subject to independent review. The graph argument removes the finite-preserved-sector restriction using the already cited local renormalization framework; no new analytic assumption is introduced. The domain restriction to a finite jet polynomial at each formal coefficient is the definition of a formal local operator, not a finite jet cutoff.

No additional points are requested for the manuscript or documentation. No score is requested for source cancellation, a predetermined standard-gauge remainder, a new all-source anomaly theorem, infinite derivative completions, or infrared limits.

References: K. Costello, *Renormalization and Effective Field Theory* (2011), Chapter 2, https://doi.org/10.1090/surv/170 ; K. Costello and O. Gwilliam, *Factorization Algebras in Quantum Field Theory*, Volume 2 (2021), §7.2. The exact version used here is restated in `monograph/main.tex`, Theorem `thm:ct`; the pre-existing heat-kernel, local reconstruction, and family formulas are in `stage22/source-realization-note.tex`. The all-order sector-free extension and graph naturality proved above are the new claims.
