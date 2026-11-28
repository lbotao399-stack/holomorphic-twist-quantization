# The mixed-superpotential Konishi block at full momentum

In the same original action and source prescription as
[chiral_source_yukawa.md](chiral_source_yukawa.md), the mixed-coupling
local one-loop source operation is

\[
\boxed{
s_1\left[\bar\phi_i
 (\psi_+^i+i\sqrt2\bar F^{\ddagger i})\right]
\big|_{y\bar y,\,\mathrm{local}}
=-\frac{i\sqrt2}{32\pi^2}
 \bar y^{imn}y_{jmn}\bar\phi_iF^j.
}
\tag{1}
\]

The cancellation establishing (1) includes an ultraviolet-finite
ordinary source triangle with output \(F\bar\psi\).  This output
cannot be omitted on the grounds that its engineering dimension exceeds
the source dimension: its nonlocal momentum coefficient has degree minus
one, and its supersymmetry variation contributes to the full Ward sum.

## 1. Both ordinary source kernels

Let \(p\) be the momentum of the external barred scalar after the
Ward variation, and \(q\) the momentum of the external auxiliary field.
Route the source fermion momentum as \(-k\), the next internal line
as \(k+p\), and the source scalar momentum as \(k+p+q\).
The original mixed Yukawa triangle, with output
\(\bar\phi_i(p)\Psi^j(q)\), has the row kernel

\[
\bar y^{imn}y_{jmn}
\int_k\frac{
 (1,0,0,0)\,\bar{\slashed k}\,
 \bar{\slashed{k+p}}\,(1+\gamma_5)/2}
 {k^2(k+p)^2(k+p+q)^2}.
\tag{2}
\]

The row is the specified original \(\psi_+\) source component;
every output spinor entry remains open.  The hatted output row is the
unchanged original \(s_0^TC_{\widehat{\ }}\).  The measure
\(\int_k\) is the original dimensionally continued measure displayed
in `chiral_quadratic.md`, including its scale factor.

There is a second original triangle: the source fermion goes into an
antichiral Yukawa vertex, while the two scalar lines join the source,
that vertex, and the original \(+yF\phi\phi/2\) vertex.  Its
output is \(F^j(q)\bar\psi_i(p)\), with row kernel

\[
-i\bar y^{imn}y_{jmn}
\int_k\frac{
 (1,0,0,0)\,\bar{\slashed k}\,(1-\gamma_5)/2}
 {k^2(k+p)^2(k+p+q)^2}.
\tag{3}
\]

Each kernel has four literal labelled Wick matchings.  The two
interactions are distinct, so their two orders cancel the ordinary
\(1/2!\) expansion factor.  Their original Majorana \(1/2\)
coefficients and every fermion permutation sign remain included.
The certificate verifies (2) for all sixteen pairs of barred momentum
indices and all output entries, and (3) for all four barred indices.

The Fourier-space transformations are
\(Q_0\Psi|_F=-i\sqrt2\Xi F\) and
\(Q_0\Psi|_{\partial\bar\phi}=-\sqrt2\bar{\slashed p}\Xi\bar\phi\),
with the original \(\Xi=(-1,0,0,0)^T\).  Consequently, the
complete two-field variation of (2) and (3) is

\[
\begin{aligned}
&i\sqrt2\bar y^{imn}y_{jmn}\bar\phi_iF^j
\int_k\frac{
(1,0,0,0)
 [\bar{\slashed k}\bar{\slashed{k+p}}
  -\bar{\slashed k}\bar{\slashed p}]
(1,0,0,0)^T}
 {k^2(k+p)^2(k+p+q)^2}\\
&\hspace{1cm}=
-i\sqrt2\bar y^{imn}y_{jmn}\bar\phi_iF^j
\int_k\frac{\bar k^2}{k^2(k+p)^2(k+p+q)^2}.
\end{aligned}
\tag{4}
\]

The matrix identity used here is

\[
\bar{\slashed k}\bar{\slashed{k+p}}
-\bar{\slashed k}\bar{\slashed p}
=-\bar k^2\mathbf1.
\tag{5}
\]

It cancels the barred bivector and all additional momentum-dependent
triangle terms **before integration**.  Neither an equation of motion
nor an external momentum restriction is needed.

## 2. Bulk amplitude, classical partner, and poles

The original auxiliary two-point amplitude is
\(\bar y^{imn}y_{jmn}/2\) times the complete scalar bubble.
Its antibracket with \(i\sqrt2\bar\phi_i\bar F^{\ddagger i}\)
has the Batalin–Vilkovisky minus sign.  It contributes

\[
-\frac{i\sqrt2}{2}\bar y^{imn}y_{jmn}\bar\phi_iF^j
\int_k\frac1{(k+p)^2(k+p+q)^2}.
\tag{6}
\]

The full classical source partner is
\(-i\sqrt2\bar y^{ijk}\bar\phi_i\bar\phi_j\bar\phi_k/2\).
Its insertion with \(+y_{jmn}F^j\phi^m\phi^n/2\) has six
scalar pairings.  Its ordinary one-loop amplitude is

\[
-\frac{3i\sqrt2}{2}\bar y^{imn}y_{jmn}\bar\phi_iF^j
\int_k\frac1{(k+p)^2(k+p+q)^2}.
\tag{7}
\]

Equation (7) is subtracted in the source recovery.  Thus the complete
continued Ward kernel is exactly

\[
\begin{aligned}
&i\sqrt2\bar y^{imn}y_{jmn}\bar\phi_iF^j
\left[
 \int_k\frac1{(k+p)^2(k+p+q)^2}
 -\int_k\frac{\bar k^2}{k^2(k+p)^2(k+p+q)^2}
\right]\\
&\hspace{1cm}=
i\sqrt2\bar y^{imn}y_{jmn}\bar\phi_iF^j
\int_k\frac{\hat k^2}{k^2(k+p)^2(k+p+q)^2}.
\end{aligned}
\tag{8}
\]

The ordinary pole coefficients are
\(-1/2,-1,+3/2\); their sum is zero.  Strict bulk, source, and
partner counterterms have coefficients \(+1/2,+1,-3/2\), and
their sum is also zero.  The computed finite scalar kinetic and
quartic restoring terms contain no \(\bar F\), and therefore
add no term to (6).  The prescribed independent homogeneous finite
source and partner terms are zero.

## 3. Exact continued integral and local residue

The same Feynman parameters as in equation (7) of
`chiral_source_yukawa.md` give

\[
\begin{aligned}
\int_k\frac{\hat k^2}{k^2(k+p)^2(k+p+q)^2}
={}&\frac{e^{\gamma_{\rm E}\epsilon}\mu^{2\epsilon}}{16\pi^2}
\int_0^1dx_2\int_0^{1-x_2}dx_3\;
\Bigg[
\frac{-\epsilon\Gamma(\epsilon)}
 {\bigl[(1-x_2-x_3)x_2p^2
 +(1-x_2-x_3)x_3(p+q)^2+x_2x_3q^2\bigr]^\epsilon}
\\
&\hspace{1cm}+
\frac{[x_2\hat p+x_3(\hat p+\hat q)]^2\Gamma(1+\epsilon)}
 {\bigl[(1-x_2-x_3)x_2p^2
 +(1-x_2-x_3)x_3(p+q)^2+x_2x_3q^2\bigr]^{1+\epsilon}}
\Bigg].
\end{aligned}
\tag{9}
\]

The second term is a finite nonlocal hatted remainder.  It is recorded
as part of the continued kernel and is not dropped before later
sewing.  The first term has local limit

\[
\frac1{16\pi^2}
\lim_{\epsilon\to0}\left[-\frac\epsilon2\Gamma(\epsilon)\right]
=-\frac1{32\pi^2},
\tag{10}
\]

which proves (1).

As an independent insertion check, the original antiholomorphic
superpotential breaking

\[
-i\sqrt2\bar y^{ijk}\bar\phi_i(\partial_M\bar\phi_j)
 \Xi^TC_d\hat\gamma^M\frac{1+\gamma_5}{2}\Psi_k
\]

with the original \(+yF\phi\phi/2\) vertex produces the same
local residue.  Both vertex orders, their Majorana reversal signs,
and their full hatted words are recorded in the certificate.

## 4. Reproduction and scope

```bash
python stage30/chiral_source_mixed.py --check
```

The fifty-three exact checks include the two ordinary source kernels,
the complete two-field species census, every barred spinor/momentum
entry, the full-momentum cancellation (5), six classical-partner
pairings, strict pole cancellation, the finite hatted integral, and
the independent original action-breaking triangles.

Together with the pure-\(y^2\) calculation, the established massless
two-field local result is

\[
-\frac{i\sqrt2}{32\pi^2}
\left[
 \frac12\sum_{m,n}y_{imn}y_{jmn}\psi_a^i\psi^{aj}
 +\sum_{m,n}y_{imn}y_{jmn}\phi^iF^j
 +\bar y^{imn}y_{jmn}\bar\phi_iF^j
\right].
\tag{11}
\]

This is the explicitly normalized gaugeless source result.  Charged
matter requires the corresponding gauge Ward restoration; the full
physical-current identification and general \(Q_1,Q_2,Q_3\) remain
outside this block.
