# A direct BMHV calculation of the completed matter source

The result proved here is the one-loop, order-\(g^2\), two-gaugino coefficient of the original completed source

\[
\operatorname{tr}\!\left(
 \bar\phi(\psi_+ + i\sqrt2\,\bar F^\ddagger)\right),
 \qquad W=\bar W=0,
\]

for one adjoint chiral multiplet and a semisimple gauge algebra. The source is renormalized as a gauge-invariant normal product with its classical normalization fixed. The computation uses the original matter action and its dimensionally regulated supersymmetry breaking. It does not use the axial-current triangle from Stage26 as input.

The complete original four-component amputated output is

\[
\frac{2i\sqrt2\,g^2}{16\pi^2}
 F_{Cxy}F_{Dxy}\,
 \epsilon^{\dot b\dot c}
 \quad\text{on }\bar\lambda^C_{\dot b}\bar\lambda^D_{\dot c},
\]

and every entry containing an undotted external gaugino is zero. The factor two is the second derivative of a quadratic fermion density. Since the manuscript uses \(t_A=i\rho_A\), the identity

\[
 \operatorname{tr}_{\mathrm{ad}}(t_Ct_D)=F_{Cxy}F_{Dxy}
\]

gives the local density

\[
\boxed{
 Q_1\operatorname{tr}\!\left(
  \bar\phi(\psi_+ +i\sqrt2\bar F^\ddagger)\right)
 \big|_{\bar\lambda\bar\lambda}
 =\frac{i\sqrt2\,g^2}{16\pi^2}
   \operatorname{tr}_{\mathrm{ad}}
    (\bar\lambda_{\dot a}\bar\lambda^{\dot a}).
}
\]

This is a partial completion of score item E3. It does not establish every matter letter pair, nonzero superpotential channels, arbitrary complex matter representations, or other antifield outputs.

## The original action and its continuation

The four-component packaging of the original matter fermions is
\(\chi=(\psi_+,\psi_-,\bar\psi_{\dot+},\bar\psi_{\dot-})\).
It uses exactly the matrices \(C,\gamma^\mu,\gamma_5\) reconstructed from the manuscript in `stage25/conventions.py`; no new field or external-state identification is introduced. In this packaging the chiral action is

\[
\begin{aligned}
S_{\rm matter}=\int\!d^dx\;\big[&
 -(\nabla_M\bar\phi)^a(\nabla_M\phi)^a
 +\tfrac12\chi^{aT}C_d\gamma^M\nabla_M\chi^a
 +\bar F^aF^a
 -igF_{abc}\bar\phi^aD^b\phi^c\\
&+\sqrt2gF_{abc}\chi^{aT}C_d
 \big(\operatorname{diag}(1,1,0,0)\bar\phi^c
     -\operatorname{diag}(0,0,1,1)\phi^c\big)\Lambda^b
 \big].
\end{aligned}
\]

The diagonal matrices merely write the two original Weyl Yukawa couplings in the four-component kinetic notation. All original external gaugino indices remain free throughout the calculation. In particular the antichiral term is the literal manuscript term

\[
 -\sqrt2gF_{abc}\,\epsilon^{\dot a\dot b}
       \bar\psi^a_{\dot a}\bar\lambda^b_{\dot b}\phi^c.
\]

The full vector-multiplet action, ghosts and gauge fixing are those of Stage25. The covariant derivative is \(\nabla_M=\partial_M+g[V_M,\cdot]\). For the matter multiplet use

\[
\begin{aligned}
 Q_d\phi&=i\sqrt2\,\Xi^TC_d\chi,& Q_d\bar\phi&=0,\\
 Q_d\chi&=-i\sqrt2\,\Xi F
              +i\sqrt2\,\gamma^M\Xi\nabla_M\bar\phi,&Q_d F&=0,\\
 Q_d\bar F&=i\sqrt2\,\Xi^TC_d\gamma^M\nabla_M\chi
              +2ig[\Xi^TC_d\Lambda,\bar\phi].
\end{aligned}
\]

The physical spinor is the already fixed Stage25 spinor \(\Xi=(-1,0,0,0)\). The barred parts give, without rescaling,

\[
 Q\phi=-i\sqrt2\psi_-,\quad
 Q\psi_+=i\sqrt2F,\quad Q\psi_-=0,\quad
 Q\bar\psi_{\dot a}
 =\sqrt2\,\xi^b\sigma^\mu_{b\dot a}\nabla_\mu\bar\phi.
\]

The program checks these identities for every original component and Lorentz index. The free action is invariant in the continued Clifford algebra: the symmetric part of \(\gamma^M\gamma^N\) cancels the scalar variation, while the \(F\)-dependent fermion variation cancels the variation of \(\bar FF\). Thus there is no omitted free two-field breaking insertion.

The completed source has the evanescent insertion

\[
 E_{\bar\phi\Psi}
 =i\sqrt2\,\bar\phi^A
       (\widehat\gamma^{m}\Xi)_+
       \widehat\nabla_m\bar\phi^B.
\]

Both its linear and gauge-covariant nonlinear terms are included. Its constant-spinor hat word is retained through graph assembly. The antifield completion is therefore used in deriving the source insertion; it is not silently omitted when the physical-field output is evaluated.

## Deriving the breaking vertices

Gauge variation of the original matter-fermion kinetic coupling gives

\[
 -\frac{ig}{2}F_{abc}
 (C_d\gamma^M)_{ik}
 (\Xi^TC_d\gamma_M)_j
 \chi_i^a\Lambda_j^b\chi_k^c.
\]

The minus sign comes from passing the odd supersymmetry variation through the first matter fermion. Variation of \(\phi\) in the original antichiral Yukawa gives

\[
 -2igF_{abc}
 \big(C_d\operatorname{diag}(0,0,1,1)\big)_{ij}
 (\Xi^TC_d)_k
 \chi_i^a\Lambda_j^b\chi_k^c.
\]

These are the complete three-fermion terms in the matter part of \(\Delta_0=\tfrac12(S_d,S_d)\) at first order in the rigid ghost. The relative coefficient is derived from \(Q_d\phi=i\sqrt2\Xi^TC_d\chi\) and the literal Yukawa coefficient. It is not chosen by matching a known anomaly.

At four dimensions their sum is zero after symmetrizing the two matter-spinor slots, as required by the adjoint color antisymmetry and Grassmann signs. `matter_bmhv.py` checks all 64 entries of this Fierz identity. Their continued hat contractions differ, so imposing that four-dimensional identity inside the regulated loop would erase the finite residue.

The only other breaking sector capable of entering the selected field channel is, modulo a total derivative,

\[
 -2igF_{abc}(\nabla_M\bar\phi)^a(\phi^c+\bar\phi^c)
    \Xi^TC_d\gamma^M\operatorname{diag}(1,1,0,0)\Lambda^b.
\]

It follows by adding the variation of the scalar kinetic action, the \(D\)-coupling and the derivative term in \(Q_d\chi\) applied to the Yukawa action. Its barred part is identically zero; its hatted part is retained. The explicit loop calculation gives zero in the complete two-gaugino output, with all external components present.

## Exhausting the graph content

`matter_konishi_scope.py` independently enumerates all original field-species possibilities. It includes the gaugino, gluon, ghost, matter-fermion, scalar and auxiliary cubic vertices, both original quartic vertices, and a superset of the remaining cubic and quartic breaking sectors. Every vertex in a one-loop 1PI graph has two internal slots.

Of 276 candidate vertex words, only five species words survive:

| source | ordinary/breaking vertices | internal lines |
| --- | --- | --- |
| linear \(E_{\bar\phi\Psi}\) | two antichiral Yukawa vertices | two scalars, one matter fermion |
| \(\bar\phi\psi_+\) | three-fermion matter breaking, antichiral Yukawa, in either order | one scalar, two matter fermions |
| \(\bar\phi\psi_+\) | scalar-derivative breaking, antichiral Yukawa, in either order | two scalars, one matter fermion |

The nonlinear evanescent source and one cubic vertex cannot expose two gauginos. Pure-gauge, ghost, auxiliary, field-strength and quartic breaking sectors fail the same external field-species condition. All surviving words have numerator rank two and three propagator denominators. The actual nonzero amplitude comes entirely from the three-fermion breaking. The evanescent-source and scalar-derivative amplitudes vanish.

The same program separately enumerates **all connected** pairings, without imposing the 1PI condition. In addition to eight labelled ring matchings it finds eight labelled bridge matchings. Six have a source--Yukawa matter bubble joined by a gaugino bridge to the pure-gauge three-gaugino breaking. Two have a source--matter-breaking bubble joined by a gluon bridge to the gaugino--gluon vertex. Closing the Konishi source identifies the two matter colors in every such bubble. Its color factor is therefore

\[
 F_{aAa}=\operatorname{tr}_{\mathrm{ad}}(\rho_A)=0
\]

before loop integration, separately for every spinor and momentum component. A connected self-tadpole would leave the bivalent matter source between a matter vertex and a pure-gauge vertex; its remaining matter leg has no compatible propagator to that gauge or gaugino leg. The exhaustive pairing calculation finds no species-compatible connected self-tadpole. Quartic graphs remain excluded. Thus the closed-source result also exhausts the connected one-loop two-gaugino channel. The untraced open-color table is claimed only as the computed 1PI tensor.

Because the original source is odd, the Ward coefficient is

\[
 \operatorname{LIM}\bigl([E_{\bar\phi\Psi}]\Gamma^{(1)}
       -[\Delta_0\otimes\bar\phi\Psi]\Gamma^{(1)}\bigr)
 +(\delta S_{\rm fin},\bar\phi\Psi)
 +s_4\delta O_{\rm fin}-\delta P_{\rm fin}.
\]

The minus sign is included explicitly. Both orientations and both external-fermion assignments are summed with their Wick signs.

## The loop numerator and the dimensional integral

The independent replay `matter_wick_replay.py` uses full explicit Clifford matrices for one and three hat directions. It does not import the ring evaluator, the open-word metric reduction or the checked-tensor arithmetic. Internal spinors are unrestricted in these representations. All original external four-component spinor indices are contracted only at the ends of the graph, and every internal matrix word is evaluated in full.

The two allowed matter Wick matchings have opposite Grassmann signs and opposite adjoint-color signs. They therefore add with the symmetrized breaking tensor. The sum over the four physical loop-momentum directions is zero. Each hat direction contributes

\[
 -4i\,\epsilon^{\dot b\dot c}
\]

to the rank-two numerator, in units \(\sqrt2g^2F_{Cxy}F_{Dxy}\). The Clifford identities used are just
\(\Gamma_m^2=-1\) and the zero bilinear of an antisymmetric \(\Gamma_m\) with the same constant spinor. There are only two internal slash numerators, so this gives the exact dependence on \(n=d-4\), rather than an interpolation from integer dimensions:

\[
 \frac{-4i\,n}{4+n}\epsilon^{\dot b\dot c}.
\]

For an infrared mass used only to extract the ultraviolet local part,

\[
\begin{aligned}
 \mu^{2\epsilon}\int\frac{d^{4-2\epsilon}k}{(2\pi)^{4-2\epsilon}}
 \frac{k_Mk_N}{(k^2+m^2)^3}
 &=\frac{\delta_{MN}}{64\pi^2}
      \Gamma(\epsilon)
      \left(\frac{4\pi\mu^2}{m^2}\right)^{\epsilon},\\
 \lim_{\epsilon\to0}\mu^{2\epsilon}
 \int\frac{d^{4-2\epsilon}k}{(2\pi)^{4-2\epsilon}}
 \frac{\widehat k^2}{(k^2+m^2)^3}
 &=-\frac1{32\pi^2}.
\end{aligned}
\]

Here \(n=-2\epsilon\). The full radial factor cancels the angular denominator before the finite part is taken:

\[
 \frac{(2+n/2)/2}{4+n}=\frac14.
\]

Consequently the finite coefficient is \(2i\), with no ordinary pole and no dependence on the infrared mass. The code checks the vanishing ordinary pole separately for every source category, angular rank and vertex ordering: 48 such sequence checks. No cancellation between different radial tensor ranks is used.

Before tracing the source colors, the complete output is

\[
 \frac{i\sqrt2g^2}{16\pi^2}
 \big(F_{ACx}F_{BDx}+F_{ADx}F_{BCx}\big)
 \epsilon^{\dot b\dot c}.
\]

Every original undotted output entry is zero. Closing the source colors gives the displayed coefficient \(2iF_{Cxy}F_{Dxy}\). The independent \(\bar\phi\psi_-\) source, which has **no** \(\bar F^\ddagger\) completion, gives zero in all 16 external entries.

## Finite bulk and composite counterterms

The BMHV action above is gauge invariant. The adjoint matter fermion admits the same vectorlike dimensional kinetic continuation as the gaugino; no chiral gauge-current allocation is needed for this real representation. Use gauge-preserving subtraction and the finite supersymmetry restoration already allowed by A1.

The complete source contains two matter coordinates in each term:

\[
 \bar\phi\psi_+,
 \qquad i\sqrt2\bar\phi\bar F^\ddagger.
\]

Any local polynomial bulk antibracket differentiates one source factor and leaves the other matter coordinate. Therefore, for **arbitrary** finite restoring coefficients, including antifield-dependent counterterms,

\[
 (\delta S_{\rm fin},\bar\phi\Psi)
       \big|_{\bar\lambda\bar\lambda}=0.
\]

This is a polynomial field-content statement; it does not require setting a matter kinetic counterterm to zero or pretending that the source has no antifield completion.

For the composite source, fix the gauge-invariant normal product and the classical normalization. At \(W=0\) the classical insertion \(P=s_4O\) is identically zero and is renormalized linearly as zero. A finite source change can shift the two-gaugino coefficient only if its classical differential has a pure two-gaugino term. A source counterterm containing matter cannot do that, because the \(W=0\) action and transformations preserve the ideal generated by the matter coordinates. At source dimension \(5/2\), ghost number zero and odd statistical parity, the pure-gauge terms capable of producing this output are a derivative of one gaugino, a vector antifield multiplied by the polynomial rigid ghost, or \(V\bar\lambda\). The first two are single-adjoint expressions. Their gauge-invariant singlet traces vanish for a semisimple algebra:

\[
 \operatorname{tr}_{\mathcal R}(\nabla\bar\lambda)=0,
 \qquad \operatorname{tr}_{\mathcal R}(V^\ddagger)=0.
\]

Indeed a semisimple algebra equals its commutator algebra, and the trace of every represented commutator is zero. The noninvariant expression \(\operatorname{tr}_{\mathcal R}(V_{+\dot a}\bar\lambda^{\dot a})\) is not an allowed finite redefinition of the gauge-invariant source.

There are also ghost-antifield expressions of the correct source dimension, for example \(\operatorname{tr}(c\lambda^\ddagger)\). They have not been discarded merely because they contain ghosts: at first degree in the rigid ghost their classical variation retains the gauge ghost or an antifield. The equation-of-motion term is multiplied by \(c\), and the rigid-supersymmetry variation of an antifield is still antifield-dependent. The rigid term in \(Q_dc\) starts at degree two. Thus these terms have no pure two-gaugino coefficient in the channel computed here. Nonminimal antighost and auxiliary-gauge-fixing candidates similarly retain a nonminimal field. These dimension, ghost-degree and field-content facts fix the computed pure two-gaugino coefficient within the stated gauge-invariant prescription. They do not classify every open-color contact counterterm or every other output channel.

At rigid-ghost degree zero, \(c\lambda^\ddagger\) cannot make \(V\bar\lambda\) a strictly gauge-BRST-closed local counterterm: variation of the latter contains \((\partial c)\bar\lambda\), whereas the equation-of-motion part of the former contains \(c\,\partial\bar\lambda\), with no derivative of the gauge ghost. There is no dimension-\(5/2\), ghost-number-zero completion that cancels the derivative-of-ghost coefficient pointwise. Trading the two terms by integration by parts leaves a derivative of the arbitrary position-dependent source. Closure only modulo a total derivative is not the gauge-invariant local normal-product prescription fixed here.

## Independent comparison with the heat-kernel calculation

`matter_konishi_compare.py` reads the already computed `stage23/manuscript_konishi.json` only after the dimensional-regularization amplitudes have been generated. Stage23's raw total-BV term is

\[
 \frac{i\sqrt2g^2}{32\pi^2}
    \operatorname{tr}_{\mathcal R}
       ((\partial_{+\dot a}c)\bar\lambda^{\dot a}).
\]

Its explicitly checked representative correction uses

\[
 s_4\operatorname{tr}_{\mathcal R}(V_{+\dot a}\bar\lambda^{\dot a})
 =\operatorname{tr}_{\mathcal R}((\partial_{+\dot a}c)\bar\lambda^{\dot a})
  -2\operatorname{tr}_{\mathcal R}(\bar\lambda_{\dot a}\bar\lambda^{\dot a}).
\]

The resulting heat-kernel Noether coefficient is \(i\sqrt2\), in units \(g^2/(16\pi^2)\). The dimensional calculation independently gives exactly the same coefficient. The comparison checks all 16 original external-spinor entries and eight entries of the source normalization identity. It uses no on-shell momentum substitution and discards no external component. It compares the stated two-background coefficient after the explicit gauge-BRST correction; it does not promote Stage23's calculation to a full source-descent theorem.

## Reproduction and controls

```bash
python stage27/matter_bmhv.py
python stage27/matter_konishi_residue.py
python stage27/matter_wick_replay.py
python stage27/matter_konishi_scope.py
python stage27/matter_konishi_compare.py
```

The checks include 94 original-convention/Fierz/BV-completion identities, 192 independent actual-Clifford tensor entries, 48 separate sequence-pole cancellations, complete field-species enumeration and the full-spinor heat-kernel comparison. The source completion is checked directly against the literal Stage22 BV matrix, without a transferred field or anomaly coefficient. Omitting the \(Q\phi\) Yukawa variation produces an ordinary pole; omitting hatted matter propagators erases the nonzero anomaly. The wrong source component vanishes. The nonzero-pole control is reported only as a pole control: its angular finite term is not mislabeled as a complete massive finite integral.
