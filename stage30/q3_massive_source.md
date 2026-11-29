# Original completed source with one bilinear mass insertion

For the original completed matter source

\[
\bar\phi_i\bigl(\psi_+^i+i\sqrt2\bar F^{\ddagger i}\bigr),
\]

the complete one-loop local source Ward coefficient with one holomorphic
Yukawa coupling, one bilinear mass, and one auxiliary output is

\[
\boxed{
-\frac{i\sqrt2}{32\pi^2}
\sum_{D,m,n}y_{Dmn}(m_{mn}+\bar m^{mn})F^D.
}
\tag{1}
\]

The result uses the original BMHV Majorana continuation, zero gauge
coupling, strict pole subtraction, the previously calculated bulk
restoration, and zero independent finite source and partner
counterterms.  Equation (1) is a specified source coefficient.  Its
normalization can be changed by finite composite-source redefinitions.
It is not a claim of the full gauged source identity or of the complete
physical \(Q_1,Q_2,Q_3\).

The full continued-momentum amplitude and its nonlocal hatted term are
retained below.  In particular, no external hatted momentum is set to
zero in obtaining (1).

## 1. Original mass vertex and all labelled contractions

The original propagator and the quadratic mass kernel are

\[
-\frac{i\slashed k C_d^{-1}}{k^2},
\qquad
C_d\left[m\frac{1+\gamma_5}{2}
          -\bar m\frac{1-\gamma_5}{2}\right],
\qquad
\slashed k^2=-k^2.
\tag{2}
\]

Both masses are symmetric in their original flavour slots.  They may be
independent complex Euclidean parameters.  The two factors with
\(\gamma_5\) in (2) are the original chiral vertex matrices.
The first mass insertion in the original propagator is therefore

\[
-\frac{\slashed k
 \left[m(1+\gamma_5)/2-\bar m(1-\gamma_5)/2\right]
 \slashed k C_d^{-1}}{(k^2)^2}.
\tag{3}
\]

In its two holomorphic spinor slots, the numerator of (3) is

\[
\left(\bar k^2\bar m^{mn}-\hat k^2m_{mn}\right)
\epsilon^{ab}.
\tag{4}
\]

In particular the hatted term contains \(m\), not \(\bar m\).
Using a four-dimensional massive propagator in place of (3) would
delete this term.

The only one-loop one-particle-irreducible species are the source,
one holomorphic Yukawa vertex, and one of the two fermion mass vertices:

| Cubic vertex | Bilinear vertex | Labelled matchings |
| --- | --- | ---: |
| \(y\phi\Psi\Psi/2\) | \(m\Psi\Psi/2\) | 4 |
| \(y\phi\Psi\Psi/2\) | \(-\bar m\Psi\Psi/2\) | 4 |
| All other 14 cubic/bilinear species pools | | 0 |

All sixteen pools are explicitly enumerated.  The cubic choices are the
two Yukawa vertices and the two auxiliary vertices; the bilinear
choices are the two fermion and the two scalar/auxiliary mass vertices.
The surviving graph is a cycle with one scalar propagator and two
fermion propagators.  Every internal vertex has degree two, and the
external fermion is on the Yukawa vertex.  A single scalar/auxiliary
mass insertion cannot close the original species pairing.

The two original Majorana vertex factors give \(1/4\).  The factorial
for expanding two distinct action vertices cancels their two orders.
Each of the four labelled contractions is retained with its actual
Grassmann permutation.  Their sum supplies the minus sign converting
(4) to the source numerator

\[
-\sum_{m,n}y_{Dmn}
\left(\bar k^2\bar m^{mn}-\hat k^2m_{mn}\right).
\tag{5}
\]

This calculation leaves the complete output hatted spinor row open.
The certificate checks both original undotted source entries, every
output spinor column, all diagonal momentum coefficients, and every
symmetric off-diagonal momentum coefficient.  Thus mixed barred/hatted
momentum terms have been checked before integration.  They cancel in
the complete original chain, rather than after an angular average.

## 2. Complete ordinary source kernel

Let \(s_0\) be the original commuting constant hatted spinor, with
\(s_0^TC_{\widehat{\ }}s_0=1\).  Its source row remains open on the
output hatted index \(\hat a\).  For an arbitrary continued external
momentum \(p\), the full ordinary source kernel at the stated mass
order is

\[
\begin{aligned}
-\sum_{D,m,n}y_{Dmn}
\left(\frac{e^{\gamma_{\rm E}}\mu^2}{4\pi}\right)^\epsilon
\int\frac{d^{4-2\epsilon}k}{(2\pi)^{4-2\epsilon}}
\frac{\bar k^2\bar m^{mn}-\hat k^2m_{mn}}
     {(k^2)^2(k-p)^2}
\bigl(s_0^TC_{\widehat{\ }}\bigr)_{\hat a}
\psi_{+,\hat a}^D.
\end{aligned}
\tag{6}
\]

The full rank-two integral obeys the exact identity

\[
\int\frac{d^{4-2\epsilon}k}{(2\pi)^{4-2\epsilon}}
\frac{k_Mk_N}{(k^2)^2(k-p)^2}
=\left(\frac{\delta_{MN}}4
       +\frac{\epsilon p_Mp_N}{2p^2}\right)
\int\frac{d^{4-2\epsilon}k}{(2\pi)^{4-2\epsilon}}
\frac1{k^2(k-p)^2}.
\tag{7}
\]

For example, combine the squared and unsquared denominators with
\(2\int_0^1dx\,x\), and shift by \((1-x)p\).
The metric and momentum parameter integrals both have the ratio
\(1/2\) to
\(\int_0^1dx\,[x(1-x)]^{-\epsilon}\), giving the two coefficients
in (7).  Taking the hatted and barred metric contractions gives

\[
\begin{aligned}
\int\frac{d^{4-2\epsilon}k}{(2\pi)^{4-2\epsilon}}
\frac{\hat k^2}{(k^2)^2(k-p)^2}
&=\frac\epsilon2\left(\frac{\hat p^2}{p^2}-1\right)
\int\frac{d^{4-2\epsilon}k}{(2\pi)^{4-2\epsilon}}
\frac1{k^2(k-p)^2},\\
\int\frac{d^{4-2\epsilon}k}{(2\pi)^{4-2\epsilon}}
\frac{\bar k^2}{(k^2)^2(k-p)^2}
&=\left[1+\frac\epsilon2
             \left(1-\frac{\hat p^2}{p^2}\right)\right]
\int\frac{d^{4-2\epsilon}k}{(2\pi)^{4-2\epsilon}}
\frac1{k^2(k-p)^2}.
\end{aligned}
\tag{8}
\]

Consequently (6) is exactly

\[
\begin{aligned}
-\frac{e^{\gamma_{\rm E}\epsilon}}{16\pi^2}
\left(\frac{\mu^2}{p^2}\right)^\epsilon
\frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}
     {\Gamma(2-2\epsilon)}
\sum_{D,m,n}y_{Dmn}
\left[\bar m^{mn}
 +\frac\epsilon2(m_{mn}+\bar m^{mn})
    \left(1-\frac{\hat p^2}{p^2}\right)\right]
\bigl(s_0^TC_{\widehat{\ }}\bigr)_{\hat a}
\psi_{+,\hat a}^D.
\end{aligned}
\tag{9}
\]

Its ordinary ultraviolet pole is

\[
-\frac1{16\pi^2\epsilon}
\sum_{D,m,n}y_{Dmn}\bar m^{mn}
\bigl(s_0^TC_{\widehat{\ }}\bigr)_{\hat a}
\psi_{+,\hat a}^D.
\tag{10}
\]

Equation (9) is exact at one original mass insertion.  It is not a
claim that the full nonlocal massive amplitude has been resummed.
Higher mass insertions are ultraviolet convergent for this source
output and cannot alter the local coefficient (1).

## 3. The classical partner cancels the whole ordinary nonlocal term

For an arbitrary renormalizable superpotential, the original completed
source has the classical variation

\[
Q_0\left[\bar\phi_i
 (\psi_+^i+i\sqrt2\bar F^{\ddagger i})\right]
=-i\sqrt2\left[
\bar w^i\bar\phi_i
+\bar m^{ij}\bar\phi_i\bar\phi_j
+\frac12\bar y^{ijk}\bar\phi_i\bar\phi_j\bar\phi_k
\right].
\tag{11}
\]

The quadratic source term in (11) contracts with the original
\(y_{Dmn}F^D\phi^m\phi^n/2\) vertex.  There are precisely two
labelled scalar pairings.  The quadratic source has no factor \(1/2\),
so the net scalar Wick factor is one.  Its exact ordinary amplitude is

\[
-\frac{i\sqrt2 e^{\gamma_{\rm E}\epsilon}}{16\pi^2}
\left(\frac{\mu^2}{p^2}\right)^\epsilon
\frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}
     {\Gamma(2-2\epsilon)}
\sum_{D,m,n}y_{Dmn}\bar m^{mn}F^D.
\tag{12}
\]

The original transformation is \(Q_0\psi_+^D=i\sqrt2F^D\).
Thus the \(\bar m^{mn}\) term of the entire expression (9),
including its pole and nonlocal finite part, equals (12) after applying
\(Q_0\).  In the source Ward difference
\(Q_0R^{(1)}O-R^{(1)}Q_0O\), the cancellation holds before any
Laurent expansion.  The remainder is exactly

\[
\begin{aligned}
-\frac{i\sqrt2}{32\pi^2}
\sum_{D,m,n}y_{Dmn}(m_{mn}+\bar m^{mn})F^D
\left(1-\frac{\hat p^2}{p^2}\right)
e^{\gamma_{\rm E}\epsilon}
\left(\frac{\mu^2}{p^2}\right)^\epsilon
\frac{\epsilon\Gamma(\epsilon)\Gamma(1-\epsilon)^2}
     {\Gamma(2-2\epsilon)}.
\end{aligned}
\tag{13}
\]

Since

\[
\lim_{\epsilon\to0}
e^{\gamma_{\rm E}\epsilon}
\left(\frac{\mu^2}{p^2}\right)^\epsilon
\frac{\epsilon\Gamma(\epsilon)\Gamma(1-\epsilon)^2}
     {\Gamma(2-2\epsilon)}=1,
\tag{14}
\]

the finite result separates into the polynomial local summand (1)
and the explicitly retained nonlocal summand

\[
+\frac{i\sqrt2}{32\pi^2}
\sum_{D,m,n}y_{Dmn}(m_{mn}+\bar m^{mn})F^D
\frac{\hat p^2}{p^2}.
\tag{15}
\]

This separation is a decomposition of the calculated expression;
it imposes no restriction on \(p\).  The term (15) must remain available
when this kernel is inserted into a further original loop.  Pole
counterterms for (10) and (12) obey the same ordinary transformation
and cancel in the same difference.

## 4. Why this one-auxiliary coefficient is closed

The field part of the source gives exactly the two graph species in
Section 1.  The source term containing \(\bar F^{\ddagger i}\)
has only one dynamical endpoint and therefore cannot support an
ordinary one-particle-irreducible loop.  It is nevertheless essential
for the classical partner (11).

The direct source defect retains one hatted gamma between the two
identical commuting source and rigid-ghost spinors.  It vanishes
identically by the antisymmetry of
\(C_{\widehat{\ }}\Gamma^M\).  This is a closed constant-spinor
identity, not a deletion of an open output Clifford tensor.
The replay checks it with both independent constant source states.

The original matter-antifield vertices contain one quantum endpoint
under the linear off-shell transformation, and cannot support a loop
one-particle-irreducible correction.  A field-only bulk bracket with
the auxiliary-antifield part of this source leaves an explicit
\(\bar\phi_i\), so it cannot produce the single auxiliary output
specified here.  The calculated finite pure-superpotential restoring
action is also independent of \(F,\bar F\).  No additional bulk
insertion contributes to (1).

The linear partner in (11) has a single dynamical endpoint and is a
bridge in any loop graph.  Its cubic partner has the wrong field and
coupling counts for this mass-linear one-auxiliary coefficient.
An extra original fermion mass insertion changes the superficial
ultraviolet degree from zero to \(-1\).  These facts exclude the
remaining original source and partner graphs at the stated order.

The contraction with \(m_{mn}\) uses the fixed hatted Majorana flavour
pairing of the original regulator.  It is not asserted to be a
separately gauge-covariant complex-flavour tensor.  Gauge restoration
and the general charged theory remain separate.

Finally, the finite source term

\[
+\frac1{32\pi^2}
\sum_{D,m,n}y_{Dmn}(m_{mn}+\bar m^{mn})\psi_+^D
\tag{16}
\]

changes (1) by its opposite under \(Q_0\), with the corresponding
choice of source basis.  The present calculation uses zero such
independent finite terms.  Thus (1) supplies the actual source
representative in that prescription, not a new invariant anomaly
class.

## 5. Executable verification

Run

```bash
python stage30/q3_massive_source.py --check
```

The calculation independently constructs the Grassmann permutation of
each original contraction, the momentum orientation on both fermion
lines, and the full Majorana matrix chain.  Eight full matrix replays
use two source undotted entries, two normalized constant source states,
and one or three explicit hatted directions.  Every output column and
every symmetric momentum coefficient is checked.  These finite matrix
replays verify the open Clifford identities; the actual dimension
\(4-2\epsilon\) is retained symbolically in the tensor integrals.

The certificate also contains the complete sixteen-pool species
census, both scalar partner pairings, the exact rank-two integrals,
the exact nonlocal cancellation (13), and independent symmetric
three-flavour masses whose matrix products do not commute.  The
flavour contraction is evaluated in the original order without
identifying the barred and unbarred matrices.  All fourteen symbolic
checks and all literal matrix assertions pass.  The retained JSON
certificate is reproduced byte for byte by `--check`.
