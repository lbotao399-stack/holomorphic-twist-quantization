# Gauge-matter source into one scalar and one auxiliary field

For the original source

\[
\bar\phi_i(\psi_+^i+i\sqrt2\bar F^{\ddagger i}),
\]

at one loop, coupling degree \(g^2\), and
\(y=\bar y=m=\bar m=w=\bar w=0\), the ordinary field and
source-antifield graphs give the local Ward contribution

\[
\boxed{
+\frac{i\sqrt2 g^2}{64\pi^2}
\sum_A\bar\phi_j
 \left(\rho_A\rho_A+\rho_A\rho_A^T\right)^j{}_l F^l.
}
\tag{1}
\]

The covariant derivative is the original
\(\partial_M+gV_M^A\rho_A\).  Every transpose in (1) comes from
an actual original Majorana or dual-representation slot.  It is not
replaced by a Hermitian conjugate or removed by a real-representation
assumption.

Equation (1) is **the calculated ordinary source Ward contribution**,
including the ordinary source-generated auxiliary-antifield graph.
Finite bulk and source restoring terms add their actual direct
brackets, described in Section 5.  Those uncomputed coefficients are
not set to zero by this calculation.  In particular (1) is not yet a
gauge-restored general-representation \(s_1\) or the physical \(Q_1\).
It is identically zero in a real antisymmetric representation basis.

## 1. The original vertices and the auxiliary-field breaking

Use the original kinetic matrices of `stage25/conventions.py`, with
\(\slashed k^2=-k^2\), and the complete continued propagator

\[
-i\slashed k C_d^{-1}/k^2.
\]

The Majorana gauge vertex is the antisymmetric part of its full
original quadratic form.  Written out, its matrix is

\[
\begin{aligned}
gC_d\Bigg[
\bar\gamma^\mu V_\mu^A
 \left(\frac{\rho_A-\rho_A^T}{2}
       +\gamma_5\frac{\rho_A+\rho_A^T}{2}\right)
+\hat\gamma^m V_m^A\frac{\rho_A-\rho_A^T}{2}
\Bigg].
\end{aligned}
\tag{2}
\]

The action has one half of the quadratic form.  Its two labelled
Majorana attachments are retained independently in the calculation.
The axial hatted quadratic is symmetric under simultaneous spinor
and flavour transposition and vanishes in the original Grassmann
action.  It must not be reintroduced as an additional interaction.

The original scalar/vector vertex, with all momenta incoming, is

\[
ig(p_\phi-p_{\bar\phi})_M(\rho_A)^j{}_i
\bar\phi_j V_A^M\phi^i.
\tag{3}
\]

The original off-shell transformation contains

\[
Q_0\Psi\big|_F=-i\sqrt2\Xi F,
\qquad
Q_0\bar F^{\ddagger i}\big|_{\text{field degree one}}=-F^i.
\tag{4}
\]

The derivative part of \(Q_d\bar F\) is the original
\(i\sqrt2\Xi^TC_d\gamma^M\nabla_M\Psi\).
On the four-component matter packaging its covariant derivative acts
by

\[
\frac{\rho_A-\rho_A^T}{2}
+\gamma_5\frac{\rho_A+\rho_A^T}{2}.
\tag{5}
\]

Consequently the barred row in this transformation carries the dual
matrix \(-\rho_A^T\), while the hatted row carries \(\rho_A\).
This states the hatted transformation convention explicitly; it is
the covariant-derivative continuation of the original matter
transformation.  The original additional \(\lambda\bar\phi\)
term in \(Q_d\bar F\), and the gauge-BRST term, are retained in
the species census.

The \(F\)-variation of the physical fermion vertex (2) cancels
the corresponding variation of \(\bar F F\) on every barred
direction.  On a hatted direction their difference is exactly

\[
\boxed{
+i\sqrt2 g\sum_A
F^i V_m^A\,
\Xi^TC_d\hat\gamma^m
\left(\frac{\rho_A+\rho_A^T}{2}\right)_{ij}\Psi^j.
}
\tag{6}
\]

The \(\lambda F\bar\phi\) terms cancel between the original
Yukawa variation and the original nonlinear auxiliary transformation;
they contain no hatted gamma whose continuation could change that
cancellation.  Formula (6) supplies an independent action-breaking
insertion for checking the ordinary source calculation.

## 2. Complete one-loop species census for this output

The certificate enumerates all sixty-four ordered pairs of the eight
original cubic gauge vertices and both quartic gauge vertices.  The
cubics are the three-vector, gaugino/vector, ghost/vector,
matter/vector, scalar/vector, two gauge-Yukawa, and scalar/\(D\)
vertices.

For the requested \(\bar\phi F\) Ward output, the nonzero
ordinary source graph comes from the scalar/vector and matter/vector
vertices.  It has two labelled Majorana attachments, each with the
original fermion-vertex factor \(1/2\).  The gauge-Yukawa cycles
have a right-chiral external matter slot.  Their full output is kept
in the census, but the exact transformation (4) supplies no \(F\)
from that slot, before any momentum integration.

The ordinary insertion can also produce an auxiliary antifield from
an **action vertex**, even though the explicit auxiliary-antifield
part of the source has only one dynamical endpoint.  This is the
required additional graph:

| Source | First action vertex | Second action vertex | Output | Pairings |
| --- | --- | --- | --- | ---: |
| \(\bar\phi\Psi_+\) | \(\bar\phi V\phi\) | \(\Psi V\Psi/2\) | \(\bar\phi\Psi\) | 2 |
| \(\bar\phi\Psi_+\) | \(\bar\phi V\phi\) | \((Q_d\bar F)\bar F^\ddagger\), derivative gauge part | \(\bar\phi\bar F^\ddagger\) | 1 |

All twenty-four pairs of one original \(\bar F^\ddagger\)
gauge vertex and one ordinary cubic vertex are included.  The
\(\lambda\bar\phi\bar F^\ddagger\) vertex gives no cycle of
the required species.  The eight gauge-BRST auxiliary-antifield
pools with the original rigid ghost mixing also give zero.  The
sixty-four pools starting from the explicit
\(\bar\phi\bar F^\ddagger\) source term have a source bridge
and no one-particle-irreducible cycle.  Antifields are never treated
as propagating fields.

## 3. Exact cancellation of the ordinary continued kernels

Let \(p\) be the external barred-scalar momentum and \(q\) the
external matter or auxiliary momentum.  Route the internal momenta
as \(k\) on the source fermion line, \(k+q\) on the vector line,
and \(k+p+q\) on the scalar line.  The scalar vertex then supplies
\(k+2p+q\).

The source's original row is the \(+\) undotted row with its
unchanged constant hatted factor \(s_0^TC_{\widehat{\ }}\).
Every output spinor entry is retained in the matrix replay.  Before
integration, applying (4) to the two ordinary graphs gives the
following coefficients on a diagonal momentum pair; all entries
multiply \(ig^2\sqrt2\bar\phi_j F^l\):

| Direction | Variation of the ordinary field-source graph | Variation of the source-generated antifield graph |
| --- | --- | --- |
| Barred | \(-[\rho_A\rho_A]^j{}_l\) | \(+[\rho_A\rho_A]^j{}_l\) |
| Hatted | \(-[\rho_A(\rho_A-\rho_A^T)/2]^j{}_l\) | \(-[\rho_A\rho_A^T]^j{}_l\) |

The cancellation in the barred row is an identity of the complete
matrix kernel.  It cancels its ordinary pole and its full nonlocal
finite part.  The sum in the hatted row is
\(-[\rho_A(\rho_A+\rho_A^T)/2]^j{}_l\).

Every off-diagonal loop/scalar-vertex momentum coefficient is also
checked.  Mixed barred/hatted terms have zero \(F\) output.
For two distinct hatted directions,
\(C_{\widehat{\ }}\Gamma^{[mn]}\) is antisymmetric; its bilinear
between the identical commuting constant spinors is zero.  The
remaining scalar contraction is therefore the exact full kernel

\[
\begin{aligned}
-i\sqrt2 g^2\sum_A\bar\phi_j(p)
\left[\rho_A\frac{\rho_A+\rho_A^T}{2}\right]^j{}_l F^l(q)
\left(\frac{e^{\gamma_{\rm E}}\mu^2}{4\pi}\right)^\epsilon
\int\frac{d^{4-2\epsilon}k}{(2\pi)^{4-2\epsilon}}
\frac{\hat k\mathbin{\cdot}(\hat k+2\hat p+\hat q)}
     {k^2(k+q)^2(k+p+q)^2}.
\end{aligned}
\tag{7}
\]

No external hatted momentum is restricted in (7).  The source-first
insertion of the independent odd breaking (6) with the scalar/vector
vertex has exactly the same kernel, including its original minus
Ward sign.  This equality is verified for each original spinor,
flavour, and momentum entry.

## 4. Complete continued integral and the finite local coefficient

Introduce \(x_0,x_1,x_2\geq0\),
\(x_0+x_1+x_2=1\), in the order of the three denominators in (7).
The shift is

\[
k=\ell-x_2p-(x_1+x_2)q.
\]

After integrating \(\ell\), the integral in (7) is exactly

\[
\begin{aligned}
\frac{e^{\gamma_{\rm E}\epsilon}\mu^{2\epsilon}}{16\pi^2}
\int_0^1dx_1\int_0^{1-x_1}dx_2\;
\Bigg\{&
\frac{-\epsilon\Gamma(\epsilon)}
 {[x_0x_1q^2+x_0x_2(p+q)^2+x_1x_2p^2]^\epsilon}
\\
&+\Gamma(1+\epsilon)
\frac{[x_2\hat p+(x_1+x_2)\hat q]^2
-[x_2\hat p+(x_1+x_2)\hat q]\mathbin{\cdot}(2\hat p+\hat q)}
 {[x_0x_1q^2+x_0x_2(p+q)^2+x_1x_2p^2]^{1+\epsilon}}
\Bigg\}.
\end{aligned}
\tag{8}
\]

The second term is finite and nonlocal.  It is retained for subsequent
original-loop sewing.  The first term has the local limit

\[
\frac1{16\pi^2}
\left(\int_0^1dx_1\int_0^{1-x_1}dx_2\right)
\lim_{\epsilon\to0}[-\epsilon\Gamma(\epsilon)]
=-\frac1{32\pi^2}.
\tag{9}
\]

Combining (9) with the original sign and matrix order of (7) gives
(1).  The same result follows directly from

\[
\frac{\Gamma(\epsilon)}{64\pi^2}
(-2\epsilon)
\left[-i\sqrt2 g^2\rho_A
 \frac{\rho_A+\rho_A^T}{2}\right].
\]

This calculation does not identify the finite nonlocal summand of
(8) with zero or with the local expression (1).

## 5. Ordinary bulk terms and the remaining normalization

The ordinary one-loop \(\bar F F\) amplitude is zero in this
sector: neither auxiliary field has an ordinary gauge vertex at
\(W=0\).  The ordinary one-loop \(\psi^\ddagger F\)
amplitude is also zero.  Its classical vertex has one quantum
endpoint, and no gauge interaction can supply an external \(F\)
elsewhere in a one-particle-irreducible loop.  The gauge-BRST
\(F^\ddagger cF\) vertex cannot circumvent this statement because
antifields are external, and the required single external antifield
is already \(\psi^\ddagger\).  No superfield wavefunction is
assigned to \(F\).

The source's classical partner vanishes at \(W=0\).  Its direct
evanescent defect is the original one-hatted-gamma bilinear between
identical commuting constant spinors and vanishes identically.
The finite gauge-restoring \(V\bar\lambda\) source term already
computed in Stage 28 supplies no \(\bar\phi F\) under the
classical transformation.

These facts complete the **ordinary loop** contribution for the
specified output.  They do not determine finite restoring action
coefficients.  The finite direct bulk bracket can still receive a
term from \(\psi^\ddagger F\) or \(\bar F F\).  The other
possible source differentiation leaves a matter fermion, and cannot
give \(\bar\phi F\).  Finite \(\bar\phi\psi\) and
\(\bar\phi\bar F^\ddagger\) source changes likewise affect
this representative.

For example, adding the explicit finite source polynomial

\[
-\frac{g^2}{64\pi^2}
\sum_A\bar\phi_j
 \left(\rho_A\rho_A+\rho_A\rho_A^T\right)^j{}_l\psi_+^l
\tag{10}
\]

would cancel (1) under \(Q_0\).  This exhibits its dependence on
source normalization.  Equation (10) has not been declared to be the
required gauge-restoring term: that statement needs the remaining
matter-source ordinary-BRST calculation, whose three-field channel
first occurs at coupling degree \(g^3\).  In particular the
basis-dependent matrix in (1) is not being declared an independently
gauge-invariant anomaly.

## 6. Executable evidence

```bash
python stage30/q1_gauge_matter_source.py --check
```

The program retains symbolic independent entries of a general
representation matrix.  Four full open-matrix replays use one and
three explicit hatted directions and two normalized constant hatted
spinors.  They check 2,496 original spinor/flavour entries, every
continued loop/scalar-vertex momentum pair, both literal Majorana
attachments, the source-antifield graph, and the independent
action-breaking graph.  The continued dimension in the integrals
remains \(4-2\epsilon\); no integer-dimensional fit is used.

The JSON also retains the complete original ordinary and antifield
species census, the exact unrestricted kernel (7)–(8), the calculated
local coefficient, and the explicit finite-normalization boundary.
All matrix assertions and five symbolic integral checks pass.
