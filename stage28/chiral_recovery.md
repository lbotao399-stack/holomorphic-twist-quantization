# A complex-representation source recovered directly in BMHV

## Result and scope

Keep the repository's compact semisimple gauge-group scope. Let the
matter covariant derivative be the manuscript derivative
\(\nabla_M=\partial_M+gV_M^A\rho_A\), with
\(t_A=i\rho_A\). The matrices \(\rho_A\) may be complex. They need
not be antisymmetric. The full matter representation must obey the
usual vanishing total cubic gauge-anomaly condition if the answer is
to be part of an anomaly-free quantum gauge theory. The original
massless invariant cubic \(W,\bar W\) are allowed.

For the original local source
\[
 \bar\phi_i\bigl(\psi_+^i+i\sqrt2\,\bar F^{\ddagger i}\bigr),
 \tag{1}
\]
the calculation below determines, at one loop and order \(g^2\), both
its ordinary-BRST ghost–gaugino output and its supersymmetry
two-gaugino output. Every original external spinor index and every
external momentum coefficient is retained. The finite source term
required by the first amplitude changes the second amplitude. Their
sum is the local density
\[
 \boxed{\frac{i\sqrt2\,g^2}{16\pi^2}
  \operatorname{tr}_{\mathcal R}(t_A t_B)
  \bar\lambda^A_{\dot a}\bar\lambda^{B\dot a}.}
 \tag{2}
\]
This is a coefficient in a specified renormalized original source,
not an assertion that an uncorrected BMHV source is gauge invariant.
The coefficient is obtained from two BMHV amplitudes. No heat-kernel
or anomaly-table value is used to fix it.

The calculation does not determine the other matter-pair outputs,
the higher powers of \(g\) in their fixed-gauge representatives, or
their two-loop corrections. It does determine why the naive
replacement of the adjoint colour factor fails for a complex
representation, and evaluates the missing source-restoring term.

## 1. The Majorana continuation and its actual gauge breaking

Use the original four-component packaging
\(\Psi=(\psi_+,\psi_-,\bar\psi_{\dot+},\bar\psi_{\dot-})\)
and the exact \(C_d,\gamma^M,\gamma_5\) of
`stage25/conventions.py`. Define the two existing matrix parts by
\[
 \rho_A^{\rm V}=\frac{\rho_A-\rho_A^T}{2},\qquad
 \rho_A^{\rm A}=\frac{\rho_A+\rho_A^T}{2}.
 \tag{3}
\]
On this packaging, the gauge generator is
\(\rho_A^{\rm V}+\gamma_5\rho_A^{\rm A}\): it acts as
\(\rho_A\) on \(\psi\), and as \(-\rho_A^T\) on
\(\bar\psi\). This is the original complex matter multiplet;
no second physical chiral multiplet has been added.

The continued fermion action is
\[
\begin{aligned}
 S_{\rm fermion,d}=\frac12\int d^dx\,\Psi^T C_d
 \bigl[&\bar\gamma^\mu\partial_\mu+\hat\gamma^m\partial_m\\
 &+g\bar\gamma^\mu V_\mu^A
       (\rho_A^{\rm V}+\gamma_5\rho_A^{\rm A})
  +g\hat\gamma^m V_m^A\rho_A^{\rm V}\bigr]\Psi.
 \tag{4}
\end{aligned}
\]
The absence of an axial hatted interaction is an identity of the
original Grassmann action. Indeed,
\[
 (C_d\hat\gamma^m\gamma_5\rho_A^{\rm A})^T
       =C_d\hat\gamma^m\gamma_5\rho_A^{\rm A},
 \qquad
 \Psi^TC_d\hat\gamma^m\gamma_5\rho_A^{\rm A}\Psi=0.
 \tag{5}
\]
It is not legitimate to replace the remaining hatted kinetic term
by a gauge-covariant chiral term that has vanished in (5).

Vary (4) with
\(s_{\rm BRST}\Psi=-gc^A(\rho_A^{\rm V}
+\gamma_5\rho_A^{\rm A})\Psi\).
The barred variation cancels. At first order in \(g\), the
derivative-of-ghost vector term cancels against the hatted vector
interaction, while the axial derivative-of-ghost quadratic is zero
by (5). The remaining cubic breaking is exactly
\[
 \boxed{\Delta_{\rm BRST}^{(g)}
  =-g\int d^dx\;c^A\Psi^TC_d\hat\gamma^m\gamma_5
          \rho_A^{\rm A}\hat\partial_m\Psi.}
 \tag{6}
\]
The nonlinear part of the same variation is also retained:
\[
\begin{aligned}
 \Delta_{\rm BRST}^{(g^2)}
  =\frac{g^2}{2}\int d^dx\;c^A V_m^B\Psi^TC_d\hat\gamma^m
   \bigl([\rho_B^{\rm A},\rho_A^{\rm A}]
       -\gamma_5\{\rho_A^{\rm A},\rho_B^{\rm V}\}\bigr)\Psi.
 \tag{7}
\end{aligned}
\]
For example, the vector part follows from
\[
 \frac{[\rho_B,\rho_A]-[\rho_B,\rho_A]^T}{2}
  -[\rho_B^{\rm V},\rho_A^{\rm V}]
   =[\rho_B^{\rm A},\rho_A^{\rm A}].
\]
The exact matrix certificate checks both (6) and (7). The quartic
vertex (7) cannot enter the particular order-\(g^2\) source channel:
it contains no scalar to contract with the source's \(\bar\phi\).

For an antisymmetric real basis, \(\rho_A^{\rm A}=0\), so (6) and
(7) vanish. A real or vectorlike representation written in an
arbitrary complex basis need not have \(\rho_A^{\rm A}=0\).
Reality of the representation and antisymmetry of its chosen matrix
realization must be distinguished.

## 2. Raw supersymmetry triangle

The original Yukawa used by the two-gaugino triangle is
\[
 -\sqrt2g\,\bar\psi_{i\dot a}\,
      \epsilon^{\dot a\dot b}\bar\lambda^A_{\dot b}
      (\rho_A)^i{}_j\phi^j.
 \tag{8}
\]
The source-to-breaking and breaking-to-Yukawa fermion propagators
are the full \(-i\slashed k C_d^{-1}/k^2\), and the scalar
propagator is \(1/k^2\). The supersymmetry-breaking insertion has
the complete vector, axial and Yukawa-variation contributions:
\[
\begin{aligned}
 +\frac{ig}{2}\Psi^T C_d\bar\gamma^\mu
      (\rho_A^{\rm V}+\gamma_5\rho_A^{\rm A})\Psi\,
      (\Xi^TC_d\bar\gamma_\mu\Lambda^A),\\
 +\frac{ig}{2}\Psi^T C_d\hat\gamma^m\rho_A^{\rm V}\Psi\,
      (\Xi^TC_d\hat\gamma_m\Lambda^A),\\
 -2ig\,\Psi_i^T C_d\frac{1-\gamma_5}{2}\Lambda^A\,
      (\rho_A)^i{}_j(\Xi^TC_d\Psi^j),
 \tag{9}
\end{aligned}
\]
where the last line is the original antichiral Weyl bilinear
in (8), with its unchanged placement and chirality. In the first
two displayed lines the gaugino is written after both matter
fermions. The script instead orders the fields as
\(\Psi\,\Lambda\,\Psi\); that odd interchange changes their
coefficient to \(-ig/2\). The script
stores its entire four-component matrix, including zero entries.
The full matter-slot antisymmetrization is done after the colour
matrices are attached. For complex matrices it cannot be replaced
by the adjoint spinor symmetrization.

The remaining variation sectors do not supply an omitted two-gaugino
term. The free matter action cancels using the symmetric Clifford
anticommutator, including the auxiliary-field variations; this
argument contains no representation matrix. The scalar-derivative
breaking has its gaugino as a free external field, multiplied by
\(\Xi^T C_d\hat\gamma^m\) and original chirality matrices.
For each of the four original external components its hatted
factor is the bilinear of one antisymmetric hatted gamma matrix
between the same commuting constant spinor, and is exactly zero.
Changing the matter representation changes its colour matrices,
not this zero spinor factor. The field-strength, auxiliary and
quartic variation sectors are included in the complete species
census in `chiral_scope.json`; none has a compatible two-gaugino
attachment at this loop and coupling degree. The pure-gauge
three-fermion variation can attach only through the matter bridge
whose semisimple trace is treated in Section 4.

The source is odd. The source-first Ward formula therefore includes
minus the breaking double insertion. Both matter Wick matchings,
both external-gaugino assignments and both ring orientations are
included with their original signs. Their unaveraged rank-two
numerator is
\[
 -4i(d-4)\operatorname{tr}_{\mathcal R}(\rho_A^T\rho_B)
       \epsilon^{\dot a\dot b}.
 \tag{10}
\]
The four physical loop-momentum directions sum to zero. Every
hatted direction gives the same coefficient in (10). This follows
from the two slash numerators, \((\Gamma^m)^2=-1\), and the zero
rank-one constant-spinor bilinear. The dependence on \(d-4\) is
therefore derived, not fitted from several integer dimensions.

The full massive radial integral used only for ultraviolet
extraction is
\[
 \mu^{2\epsilon}\int\frac{d^{4-2\epsilon}k}{(2\pi)^{4-2\epsilon}}
 \frac{k_Mk_N}{(k^2+m^2)^3}
 =\frac{\delta_{MN}}{64\pi^2}\Gamma(\epsilon)
    \left(\frac{4\pi\mu^2}{m^2}\right)^\epsilon.
 \tag{11}
\]
Set \(d-4=-2\epsilon\). Equation (10) has zero ordinary pole and
finite amputated coefficient
\[
 \frac{2i\sqrt2g^2}{16\pi^2}
  \operatorname{tr}_{\mathcal R}(\rho_A^T\rho_B)
   \epsilon^{\dot a\dot b}.
 \tag{12}
\]
All entries with an undotted original external gaugino vanish. The
second fermionic derivative of a quadratic density supplies the
factor two in (12). The raw local density is consequently
\[
 \frac{i\sqrt2g^2}{16\pi^2}
  \operatorname{tr}_{\mathcal R}(\rho_A^T\rho_B)
    \bar\lambda^A_{\dot a}\bar\lambda^{B\dot a}.
 \tag{13}
\]
For a complex representation, (13) is basis dependent and is not
the recovered source coefficient.

The direct evanescent variation of (1) contains one hatted gamma
matrix between the same two commuting constant hatted spinors and
vanishes exactly. The scalar-derivative breaking in the alternative
triangle has the same zero bilinear on its original external
gaugino. These vanish before external spinor components are
discarded; none are discarded here.

## 3. The missing ordinary-BRST triangle

Insert (6), the source (1), and the Yukawa (8). The original
external fields are now \(c^A(p)\) and \(\bar\lambda^B(q)\).
The two matter matchings have the same sign after the derivative
momentum and matter-slot exchange are included. Before angular
integration their common chain is, in units \(\sqrt2g^2\),
\[
 2i\operatorname{tr}_{\mathcal R}(\rho_A^{\rm A}\rho_B)
 \frac{\slashed k\,\hat{\slashed k}\gamma_5
                  (\slashed k+\slashed p)}
      {k^2(k+p)^2(k+p+q)^2},
 \tag{14}
\]
with its left end on the original source \(\psi_+\) and its right
end on the original antichiral Yukawa. The independent calculation
keeps the complete matrix between those original ends.

There are exactly two first-Taylor contributions. The numerator
contribution has denominator \((k^2)^3\), and its angular tensor is
\[
 \sum_m\hat\gamma^m\hat\gamma_m\gamma_5\bar\gamma^\mu
      =-(d-4)\gamma_5\bar\gamma^\mu.
 \tag{15}
\]
The denominator contribution has denominator \((k^2)^4\) and is
linear in \(2p+q\). Its two nonzero angular pairings cancel:
\[
\begin{aligned}
 \sum_m\bigl(
   \hat\gamma^m\hat\gamma_m\gamma_5\bar\gamma^\mu
   +\bar\gamma^\mu\hat\gamma^m\gamma_5\hat\gamma_m\bigr)
  &=-(d-4)\{\gamma_5,\bar\gamma^\mu\}\\
  &=0.
 \tag{16}
\end{aligned}
\]
Thus every coefficient of the external gaugino momentum \(q\)
vanishes. All four coefficients of the ghost momentum \(p\) are
evaluated. The exact engine also reruns the rank-two and rank-four
angular terms separately; no cancellation of an ordinary pole
between different radial tensor ranks is used.

The finite original BRST density is
\[
 \boxed{-\frac{i\sqrt2g^2}{32\pi^2}
   \Bigl[\operatorname{tr}_{\mathcal R}(\rho_A\rho_B)
        +\operatorname{tr}_{\mathcal R}(\rho_A^T\rho_B)\Bigr]
     (\partial_{+\dot a}c^A)\bar\lambda^{B\dot a}.}
 \tag{17}
\]
There is no ordinary pole, and no \(c\,\partial\bar\lambda\)
term. This determines the required source correction independently
of (13).

## 4. Source restoration and the recovered coefficient

At order \(\hbar g^2\), add the finite local source term
\[
 \delta\mathcal O_{\rm restore}
  =\frac{i\sqrt2g^2}{32\pi^2}
   \Bigl[\operatorname{tr}_{\mathcal R}(\rho_A\rho_B)
        +\operatorname{tr}_{\mathcal R}(\rho_A^T\rho_B)\Bigr]
      V^A_{+\dot a}\bar\lambda^{B\dot a}.
 \tag{18}
\]
Its linearized ordinary BRST variation cancels (17) pointwise,
for arbitrary local source functions. No integration by parts or
equation-of-motion identification is used for this cancellation.
The manuscript transformations give exactly
\[
 Q_-V^A_{+\dot a}=-2\bar\lambda^A_{\dot a},\qquad
 Q_-\bar\lambda^B_{\dot a}=0
 \tag{19}
\]
at the ordinary-ghost-zero coefficient. Hence the supersymmetry
variation of (18) contributes
\[
 -\frac{i\sqrt2g^2}{16\pi^2}
   \Bigl[\operatorname{tr}_{\mathcal R}(\rho_A\rho_B)
        +\operatorname{tr}_{\mathcal R}(\rho_A^T\rho_B)\Bigr]
       \bar\lambda^A_{\dot a}\bar\lambda^{B\dot a}.
 \tag{20}
\]
Adding (13) and (20) gives
\[
\begin{aligned}
 \frac{i\sqrt2g^2}{16\pi^2}
  \bigl\{\operatorname{tr}(\rho_A^T\rho_B)
      -\operatorname{tr}(\rho_A\rho_B)
      -\operatorname{tr}(\rho_A^T\rho_B)\bigr\}
       \bar\lambda^A_{\dot a}\bar\lambda^{B\dot a}
 =\frac{i\sqrt2g^2}{16\pi^2}
       \operatorname{tr}(t_A t_B)
       \bar\lambda^A_{\dot a}\bar\lambda^{B\dot a}.
 \tag{21}
\end{aligned}
\]
The unwanted transpose trace cancels. The answer is invariant under
every change of matter basis. In particular the certificate changes
an antisymmetric three-dimensional real realization by the exact
unitary matrix \(\operatorname{diag}(1,i,1)\). The raw diagonal
coefficients change from \((2i,2i,2i)\) to \((-2i,2i,-2i)\).
After (18), they are \((2i,2i,2i)\) in both bases.

The original gauge-fixing supersymmetry mixing also attaches a
ghost propagator to (17), producing connected two-gaugino bridge
graphs. They cannot be omitted by setting endpoint momentum to
zero. Equation (18) cancels their amputated ghost-source vertex
before its \(1/p^2\) propagator and original mixing row are applied.
The certificate stores both complete bridge numerators and their
zero sum. The remaining matter–pure-gauge bridges carry
\(\operatorname{tr}_{\mathcal R}\rho_A=0\) for a semisimple
algebra and vanish before momentum integration.

This does not contradict the real-adjoint source prescription in
Stage 27. In an antisymmetric real basis the coefficient in square
brackets in (18) is exactly zero. For complex matrices, (18) is a
required symmetry-restoring source term, not an optional
gauge-invariant homogeneous redefinition. The final normal product
has its gauge breaking canceled in the computed order-\(g^2\)
source channel. Requiring each individual restoring polynomial to be
classically gauge invariant would make this restoration impossible.

### Finite bulk terms and the completed source

Finite antifield terms cannot generally be dropped from a field-output
calculation: for example, a vector-antifield supersymmetry term has a
nonzero bracket with a field-strength source. The reason they do not
change the two outputs calculated here is instead the literal matter
content of (1).

The bracket lowers the combined antifield degree by one. At output
antifield degree zero it therefore pairs either the field part of the
source with an antifield-linear bulk term, or its antifield-linear
part with an antifield-free bulk term. The possibilities are exactly
as follows; derivatives on a listed spectator leave a derivative of
that same matter field.

| Source factor differentiated | Bulk factor differentiated | Factor remaining from the original source |
| --- | --- | --- |
| \(\psi_+^i\) | \(\psi_i^\ddagger\) | \(\bar\phi_i\) |
| \(\bar\phi_i\) in \(\bar\phi_i\psi_+^i\) | \(\bar\phi^{\ddagger i}\) | \(\psi_+^i\) |
| \(\bar F^{\ddagger i}\) | \(\bar F_i\) | \(\bar\phi_i\) |

Differentiating \(\bar\phi_i\) in the antifield part of (1) leaves
\(\bar F^{\ddagger i}\), and hence is absent at the requested output
degree. Bulk terms with two or more antifields are absent for the
same degree-counting reason. Every surviving term in the table
contains a matter field. Consequently none can equal either
\(\bar\lambda\bar\lambda\) or \(c\bar\lambda\), independently
of its colour tensor and of its coefficient.

This exclusion covers the complete renormalizable ghost-linear
antifield freedom, including noninvariant restoring terms. In four
dimensions the scalar, matter fermion and auxiliary dimensions are
\(1,3/2,2\); their antifields have dimensions \(3,5/2,2\).
The constant supersymmetry ghost has dimension \(-1/2\).
Thus a term containing this ghost and \(\bar\phi^\ddagger\)
has a dimension-\(3/2\) multiplier, which is a fermion. A term
containing it and \(\psi^\ddagger\) has a dimension-two
multiplier. The complete possible field families for the latter
are an auxiliary field, a derivative of a dimension-one boson, a
product of two dimension-one bosons, and an ordinary ghost–antighost
pair. The dimension-one bosons are the original vector and matter
scalars; no gauge-covariance assumption is needed for this list.
Ordinary-BRST-ghost antifield terms obey the same spectator argument.
Terms with superpotential couplings merely change these multipliers.
Inverse powers of a field are not local polynomial counterterms.

At one loop the finite bulk counterterm already carries \(\hbar\),
so its contribution to this local bracket is a tree contribution.
Closing the remaining matter fields into an additional loop would
be a two-loop term. The argument therefore does not assume the
vanishing of any uncomputed antifield-restoration coefficient.

The remaining
homogeneous source prescription fixes the classical normalization
and introduces no independent pure-gauge finite term in the
classical partner insertion. Full nonlinear source restoration
begins to require further graphs at higher coupling degree. In
particular the colour bilinear in (18) is generally not invariant
under the adjoint action, so its ordinary BRST variation also has
order-\(g^3\) terms of the form \(Vc\bar\lambda\). Their
compensating amplitudes and source terms are not supplied here.
Equation (18) restores the order-\(g^2\) source channel and fixes
the two-gaugino coefficient (21).

## 5. Nonzero invariant superpotentials

The antifield completion in (1) is not dropped. Its exact original
classical variation is
\[
 Q_0\bigl[\bar\phi_i
    (\psi_+^i+i\sqrt2\bar F^{\ddagger i})\bigr]
 =-i\sqrt2\bar\phi_i
       \frac{\partial\bar W}{\partial\bar\phi_i}.
 \tag{22}
\]
For the massless cubic \(\bar W\), this is
\(-3i\sqrt2\bar W\). It is not zero. The evanescent difference
of that source variation still vanishes: the \(\bar W\)
derivative is the same original polynomial in both dimensions,
while the remaining hatted constant-spinor bilinear is zero.

At one loop, a bivalent source and two external fields require
\[
 V_3+2V_4=2
 \tag{23}
\]
when no quadratic mixing is inserted. For a cubic breaking
insertion there is only one additional cubic vertex. The
superpotential vertices have no gaugino. If that one ordinary
vertex supplied both external gauginos, it would be the
gaugino–gaugino–vector vertex; its remaining vector could not
contract into the matter source and the superpotential breaking.
The quartic superpotential-breaking terms have at most one
gaugino. The three-scalar classical partner in (22) also has no
one-loop two-gaugino matching with its allowed one cubic vertex.

`chiral_scope.py` checks the complete connected species pairings,
including bridges, on 344 candidate words, 186 of which contain
\(W\) or \(\bar W\). None of these 186 words contributes to
the two-gaugino coefficient. Auxiliary fields and the nonlinear
source variation are included. Thus (2) remains the coefficient
of \(g^2\) for arbitrary invariant cubic chiral couplings. The
other output channels and higher coupling coefficients of
\(Q_1\) are not determined by this argument.

## 6. A genuinely chiral anomaly-free example

The colour certificate constructs all 24 generators of the
complexified \(SU(5)\) algebra on
\[
 \mathcal R=\mathbf{10}\oplus\overline{\mathbf5}
                  \oplus\mathbf5_H\oplus\overline{\mathbf5}_H.
 \tag{24}
\]
The \(\mathbf{10}\) is the exterior square of the fundamental.
The two additional five-dimensional multiplets permit nonzero
invariant cubic superpotentials while adding no gauge anomaly.
The certificate checks all 576 representation commutators and all
13,824 ordered components of the symmetrized cubic trace:
\[
 \operatorname{tr}_{\mathcal R}
       \bigl(\rho_A\{\rho_B,\rho_C\}\bigr)=0.
 \tag{25}
\]
The individual \(\mathbf{10}\) and
\(\overline{\mathbf5}\) anomalies are nonzero and opposite;
one explicitly recorded component is \(1-1=0\).
The quadratic trace is
\[
 \operatorname{tr}_{\mathcal R}(\rho_A\rho_B)
      =6\operatorname{tr}_{\mathbf5}(\rho_A\rho_B).
 \tag{26}
\]
Both cubic invariants, \(\mathbf{10}\,\mathbf{10}\,\mathbf5_H\)
and \(\mathbf{10}\,\overline{\mathbf5}\,
\overline{\mathbf5}_H\), are constructed with all 35 polynomial
monomials. Every one of their 24 gauge variations vanishes
coefficientwise. Their Euler identities give exactly the
nonclosed classical term (22). All matrix arithmetic is integral
with a checked bound on every contraction; no rational
reconstruction from floating arithmetic is used.

## Reproduction and evidence

```bash
python stage28/chiral_konishi.py
python stage28/chiral_recovery.py
python stage28/chiral_scope.py
```

- `chiral_backend.py`: directed generator contractions and exact
  original vertices, including the missing ordinary-BRST insertion.
- `chiral_konishi.json`: every original spinor entry, all eight
  external momentum variables, both colour structures, both
  source components, both vertex orders, ordinary poles, finite
  terms and separate angular-rank results.
- `chiral_recovery.json`: independent actual-Clifford replay,
  direct Taylor integration, 896 original-spinor entries,
  192 comparisons with the original engine output, Majorana
  symmetry identities and the non-real-basis control.
- `chiral_scope.json`: all graph-species records, complete
  original mixing-bridge tensors, the chiral \(SU(5)\)
  representation and all gauge-anomaly/cubic-invariance outputs.

The regulator background is the quantum action principle and the
explicit BMHV distinction between physical and evanescent
counterterms, as in [Bélusca-Maïto, Ilakovac, Mađor-Božinović and
Stöckinger, arXiv:2004.14398](https://arxiv.org/abs/2004.14398).
That paper is not used as a source for the supersymmetric
coefficient (2) or for the source correction (18); those are
calculated above from the manuscript action.
