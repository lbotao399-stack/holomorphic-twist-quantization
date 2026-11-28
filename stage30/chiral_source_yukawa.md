# An off-shell pure-superpotential Konishi source block

For the original completed source

\[
\bar\phi_i\bigl(\psi_+^i+i\sqrt2\bar F^{\ddagger i}\bigr),
\]

the local one-loop source Ward operation at coupling degree \(y^2\) is

\[
\boxed{
-\frac{i\sqrt2}{32\pi^2}
\sum_{m,n}y_{imn}y_{jmn}
\left(\frac12\psi_a^i\psi^{aj}+\phi^iF^j\right).
}
\tag{1}
\]

Equation (1) concerns the gaugeless theory in the explicit source
prescription below.  It includes the auxiliary output.  It follows both
from the ordinary source insertion and from the original action-breaking
triangles, with their complete open hatted spinor tensors.  No auxiliary
field equation enters either calculation.

The \(yy\) flavour contraction uses the original fixed hatted Majorana
flavour pairing.  It is generally not covariant in a charged complex
representation.  Equation (1) is therefore not claimed as an independently
gauge-restored contribution to the general charged theory.  The
mixed-coupling gauge Ward restoration, the other coupling coefficients,
and identification with the normalized physical current remain separate.

## 1. Action, source, and normalization

The action and propagators are those displayed completely in
[chiral_quadratic.md](chiral_quadratic.md).  In particular, the weight
is \(e^S\), the two original holomorphic vertices are

\[
\frac12y_{ijk}F^i\phi^j\phi^k,
\qquad
\frac12y_{ijk}\phi^i
 \Psi^{jT}C_d\frac{1+\gamma_5}{2}\Psi^k,
\tag{2}
\]

and the original fermion propagator is
\(-i\slashed k C_d^{-1}/k^2\), with \(\slashed k^2=-k^2\).
Both physical Weyl indices and both output hatted indices remain open.

The chosen classical supersymmetry obeys

\[
Q_0\phi^i=-i\sqrt2\psi_-^i,
\qquad Q_0\psi_+^i=i\sqrt2F^i,
\qquad Q_0\psi_-^i=Q_0F^i=Q_0\bar\phi_i=0.
\tag{3}
\]

These equations only specify the chosen component of the original
transformation; the calculation itself retains the full output spinor.
The completed source has the nonzero classical partner

\[
Q_0\left[\bar\phi_i
 (\psi_+^i+i\sqrt2\bar F^{\ddagger i})\right]
=-\frac{i\sqrt2}{2}\bar y^{ijk}
  \bar\phi_i\bar\phi_j\bar\phi_k.
\tag{4}
\]

Use strict poles of the original continued action and sources, the bulk
restoration calculated in `chiral_quadratic.md` and
`chiral_quartic.md`, and zero **independent homogeneous** finite source
and partner counterterms.  The calculated finite ordinary source
amplitudes are retained; this convention does not set them to zero.

## 2. Ordinary source insertion

The only original one-loop one-particle-irreducible triangle of the
ordinary source at coupling degree \(y^2\) has two holomorphic Yukawa
vertices.  It contains one scalar and two same-chirality fermion
propagators.  The latter retain their original hatted numerators.
The independently labelled census contains eight matchings, with the
ordinary \(1/2!\) expansion coefficient and the two \(1/2\) Majorana
vertex coefficients included.

The complete local result is

\[
\left.R^{(1)}\left[\bar\phi_i
 (\psi_+^i+i\sqrt2\bar F^{\ddagger i})\right]
\right|_{y^2,\,\mathrm{local}}
=-\frac1{32\pi^2}
 \sum_{m,n}y_{imn}y_{jmn}\phi^i\psi_+^j.
\tag{5}
\]

The original auxiliary-antifield source term has only one dynamical
leg when its antifield is external, so it supports no ordinary
one-particle-irreducible loop.  The census retains it and finds zero;
it is still present in (4) and in the bulk antibracket below.

### Full continued momentum kernel

Equation (5) does not replace the finite nonlocal hatted kernel by zero.
For external scalar momentum \(p\), external fermion momentum \(q\),
and internal fermion momenta \(k,k+p\), the original open kernel is

\[
-\sum_{m,n}y_{imn}y_{jmn}
\left(\frac{e^{\gamma_{\rm E}}\mu^2}{4\pi}\right)^\epsilon
\int\frac{d^{4-2\epsilon}k}{(2\pi)^{4-2\epsilon}}
\frac{s_0^TC_{\widehat{\ }}
 \bigl(\hat k_M\Gamma^M\bigr)
 \bigl((\hat k+\hat p)_N\Gamma^N\bigr)}
 {k^2(k+p)^2(k+p+q)^2}.
\tag{6}
\]

Here \(s_0\) is the original constant hatted spinor of the source and
rigid ghost.  The hatted charge matrix is symmetric,
\(s_0^TC_{\widehat{\ }}s_0=1\), and
\(C_{\widehat{\ }}\Gamma^M\) is antisymmetric.  The row in (6)
acts on the uncontracted output hatted spinor.  No external hatted
momentum is set to zero in (6).

For a fully explicit integral, introduce Feynman parameters
\(0\leq x_2\leq1\), \(0\leq x_3\leq1-x_2\), and shift
the loop variable by \(x_2p+x_3(p+q)\).  Equation (6), without its
displayed flavour factor, becomes

\[
\begin{aligned}
\frac{e^{\gamma_{\rm E}\epsilon}\mu^{2\epsilon}}{16\pi^2}
\int_0^1 dx_2\int_0^{1-x_2}dx_3\;
\Bigg\{&
\frac{(-2\epsilon)\Gamma(\epsilon)}2\,
\frac{s_0^TC_{\widehat{\ }}}
 {\bigl[(1-x_2-x_3)x_2p^2
 +(1-x_2-x_3)x_3(p+q)^2+x_2x_3q^2\bigr]^\epsilon}
\\
&+\Gamma(1+\epsilon)\,
\frac{s_0^TC_{\widehat{\ }}
 [(x_2\hat p+x_3(\hat p+\hat q))_M\Gamma^M]
 [((1-x_2)\hat p-x_3(\hat p+\hat q))_N\Gamma^N]}
 {\bigl[(1-x_2-x_3)x_2p^2
 +(1-x_2-x_3)x_3(p+q)^2+x_2x_3q^2\bigr]^{1+\epsilon}}
\Bigg\}.
\end{aligned}
\tag{7}
\]

The second term is ultraviolet finite and retains its complete open
Clifford word.  It must be available when this source kernel is sewn
inside another graph.  The first term gives (5), because

\[
\int_0^1dx_2\int_0^{1-x_2}dx_3=\frac12,
\qquad
\lim_{\epsilon\to0}
\frac{-\epsilon\Gamma(\epsilon)}2=-\frac12.
\tag{8}
\]

Thus (5) is the calculated local residue; (7) is the continued
finite kernel.  They are not identified with one another before
the original Ward calculation.

## 3. Independent action-breaking insertion, with all hatted tensors

Varying the original vertices (2), including the auxiliary action,
gives the two holomorphic breaking terms needed in this coefficient:

\[
\begin{aligned}
\Delta_y^{(3\Psi)}={}&
\frac{i\sqrt2}{2}y_{ijk}
 (\Xi^TC_d\Psi^i)
 \left(\Psi^{jT}C_d\frac{1+\gamma_5}{2}\Psi^k\right),\\
\Delta_y^{(\phi\bar\phi\Psi)}={}&
-i\sqrt2 y_{ijk}\phi^i(\partial_M\bar\phi_j)
 \Xi^TC_d\hat\gamma^M\frac{1+\gamma_5}{2}\Psi^k.
\end{aligned}
\tag{9}
\]

The four-dimensional factor of \(\Xi\) is the original
\((-1,0,0,0)^T\).  Terms containing \(F\phi\Psi\) cancel in
the direct off-shell variation of the two interactions in (2), rather
than by eliminating \(F\).  The source is odd, so its source-first
double insertion with (9) has the Ward sign minus.

There are three independent symmetric tensors on the two output
hatted spinor slots: the charge matrix, the product of the two
constant rows, and the pair of open one-gamma rows.  Written without
suppressing those rows, the coefficients of the logarithmic angular
integral are as follows.  All entries multiply
\(i\sqrt2\sum_{mn}y_{imn}y_{jmn}\epsilon_{ab}\).

| Original graphs | Charge matrix | \((s_0^TC_{\widehat{\ }})\otimes(s_0^TC_{\widehat{\ }})\) | \(\sum_M(s_0^TC_{\widehat{\ }}\Gamma_M)\otimes(s_0^TC_{\widehat{\ }}\Gamma^M)\) |
|---|---:|---:|---:|
| Source, cubic-fermion breaking, holomorphic Yukawa | \(0\) | \((d-4)/d\) | \(-1/d\) |
| Source, scalar-derivative breaking, holomorphic Yukawa | \(0\) | \(0\) | \(+1/d\) |
| Sum before any Laurent expansion | \(0\) | \((d-4)/d\) | \(0\) |

The first line has twenty-four literal labelled matchings and the
second has four.  In the cycle enumerator each appears in both
orientations, with its exact orientation factor \(1/2\).
In particular, the two open one-gamma rows are nonzero tensors.
Their ultraviolet poles cancel between the two original breaking
families.  Replacing either open row by its invariant scalar part
would hide this cancellation and lose a required source tensor.

The direct source defect contains a one-gamma bilinear between the
two identical commuting constant spinors.  It is identically zero
by antisymmetry of \(C_{\widehat{\ }}\Gamma^M\), after graph
assembly; this statement does not delete an open output word.

The original tensor integral supplies a radial factor
\((d/4)\Gamma(\epsilon)\), so the last line gives

\[
\frac{d-4}{d}\frac d4\Gamma(\epsilon)
=-\frac\epsilon2\Gamma(\epsilon)
\longrightarrow-\frac12.
\tag{10}
\]

For the scalar-auxiliary output, use the same derivative breaking
in (9), now with the original \(yF\phi\phi/2\) vertex.  The
two literal labelled matchings contain one original fermion and two
scalar propagators.  Their complete numerator gives the same
\(i\sqrt2(d-4)/d\) angular coefficient, multiplying
\(\sum_{mn}y_{imn}y_{jmn}\phi^iF^j\).
This independently supplies the second term in (1).

## 4. Ordinary source recovery and finite source dependence

Use the one-particle-irreducible source convention of
[stage28/recovery.md](../stage28/recovery.md):

\[
s_1\mathcal O=(\Gamma^{(1)},\mathcal O)
 +(S,R^{(1)}\mathcal O)-R^{(1)}s_0\mathcal O.
\tag{11}
\]

At pure \(y^2\), the last term has no contribution because the
full classical partner (4) contains \(\bar y\).  This is a
statement about the independent formal coupling grading, not a
deletion of that partner.  The auxiliary part of
\((\Gamma^{(1)},\mathcal O)\) uses the original
\(\bar F F\) amplitude and contains \(y\bar y\).  The
computed same-chirality scalar restoration has no auxiliary field.
Thus the pure \(y^2\) local block in (11) comes from the classical
variation of the calculated ordinary source (5):

\[
\begin{aligned}
s_1\mathcal O\big|_{y^2,\,\mathrm{local}}
&=-\frac1{32\pi^2}\sum_{m,n}y_{imn}y_{jmn}
 Q_0(\phi^i\psi_+^j)\\
&=-\frac{i\sqrt2}{32\pi^2}\sum_{m,n}y_{imn}y_{jmn}
 \left(\frac12\psi_a^i\psi^{aj}+\phi^iF^j\right).
\end{aligned}
\tag{12}
\]

The two-fermion factor \(1/2\) converts the antisymmetric amputated
two-spinor tensor to its local density.  The scalar-auxiliary term has
no identical-fermion factor.  Their next classical variation cancels
off shell:

\[
Q_0(\psi_+^i\psi_-^j+\phi^iF^j)
=i\sqrt2F^i\psi_-^j-i\sqrt2\psi_-^iF^j,
\]

which is zero after the explicitly symmetric \(yy\) contraction.

The nonlocal hatted term in (7) remains part of the continued ordinary
source.  Equation (12) states the local recovered coefficient; it
does not assert that this continued nonlocal kernel vanishes as an
open tensor.  In this pure \(y^2\) grading all such nonlocal
terms carry explicit external hatted momenta.  Their local
ultraviolet residue is fully accounted for by the open-tensor sum
in Section 3.

Adding the finite local source counterterm
\(+\sum_{mn}y_{imn}y_{jmn}\phi^i\psi_+^j/(32\pi^2)\)
removes (12) in that different source convention.  It is therefore
a calculated source-prescription contribution, not a universal
superpotential anomaly.  No such finite counterterm is added in
the prescription used for (1).

## 5. Exact reproduction

```bash
python stage30/chiral_source_yukawa.py --check
```

The certificate has fifty exact checks.  Its formal hatted evaluator
retains the charge, state, and split-gamma tensors separately.
Sixteen independent original-matrix replays use one and three hatted
Clifford directions and two normalized constant source states, keeping
every output matrix entry.  They check the formal tensor identities;
they do not fit a continued dimension from integer-dimensional data.
The ordinary source, both breaking families, original auxiliary
vertices, source antifield census, exact radial residue, and full
Feynman-parameter kernel are recorded in `chiral_source_yukawa.json`.

This establishes a new complete **local pure-\(y^2\)** off-shell
source block in the specified gaugeless prescription.  It does not
complete the mixed \(y\bar y\) block, charged-theory source
restoration, arbitrary derivative sources, or the full \(Q_1,Q_2,Q_3\).
