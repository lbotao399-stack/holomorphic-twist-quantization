# Original off-shell superpotential two-point functions

This calculation supplies the complete one-loop quadratic coefficient of
the massless cubic-superpotential sector, with both auxiliary fields and
the original Majorana continuation retained.  The coefficient has no
gauge coupling.  It is therefore an input to general matter calculations,
but does not include mixed gauge/superpotential terms, physical mass
parameters, or a composite-source normalization.

## 1. Literal action and signs

The manuscript uses the weight \(e^S\).  At zero gauge coupling its free
and cubic matter action is

\[
\begin{aligned}
\mathcal L={}&-\partial_M\bar\phi_i\partial^M\phi^i
 +\frac12\Psi^T C_d\gamma^M\partial_M\Psi+\bar F_iF^i\\
&+\frac12y_{ijk}F^i\phi^j\phi^k
 +\frac12y_{ijk}\phi^i\psi_a^j\psi^{ak}
 +\frac12\bar y^{ijk}\bar F_i\bar\phi_j\bar\phi_k
 -\frac12\bar y^{ijk}\bar\phi_i
                  \bar\psi_{\dot a j}\bar\psi^{\dot a}{}_k.
\end{aligned}
\tag{1}
\]

The symmetric tensors are the third derivatives of
\(W=y_{ijk}\phi^i\phi^j\phi^k/6\) and its independent Euclidean
antichiral counterpart.  The four-component field \(\Psi\), charge
conjugation matrix \(C_d\), and negative Clifford metric are exactly
those of `stage25/conventions.py`.  The physical Weyl indices are not
summed against a chosen external spinor.  The two Yukawa matrices in (1)
are respectively \(C_d(1+\gamma_5)/2\) and
\(-C_d(1-\gamma_5)/2\); these are the original couplings.

The propagators are

\[
\langle\phi^i(k)\bar\phi_j(-k)\rangle
 =\frac{\delta^i{}_j}{k^2},\qquad
\langle F^i(k)\bar F_j(-k)\rangle=-\delta^i{}_j,
\qquad
\langle\Psi(k)\Psi^T(-k)\rangle
 =\frac{-i\slashed k C_d^{-1}}{k^2}.
\tag{2}
\]

The fixed identity pairing in the hatted Majorana kinetic term identifies
the two flavour slots of a same-chirality propagator.  Its resulting
\(yy\) and \(\bar y\bar y\) contractions below are generally not
covariant under a change of complex matter basis.  They must be included
and restored; no gauge invariance is attributed to each separate term.

## 2. Full dimensional integrals, including external hatted momentum

The measure is
\((e^{\gamma_{\rm E}}\mu^2/(4\pi))^\epsilon
 d^{4-2\epsilon}k/(2\pi)^{4-2\epsilon}\).
In the formulas below \(p^2=\bar p^2+\hat p^2\), and
\(p^2>0\).  To display each amplitude without suppressing its
regulator dependence, its common scalar factor is

\[
\left(\frac{e^{\gamma_{\rm E}}\mu^2}{4\pi}\right)^\epsilon
\int\frac{d^{4-2\epsilon}k}{(2\pi)^{4-2\epsilon}}
\frac1{k^2(k-p)^2}
=\frac{e^{\gamma_{\rm E}\epsilon}}{16\pi^2}
 \left(\frac{\mu^2}{p^2}\right)^\epsilon
 \frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}
      {\Gamma(2-2\epsilon)}.
\tag{3}
\]

The complete tensor numerator is obtained by shifting the Feynman
parameter integral.  Relative to the scalar integral in (3),

\[
\begin{aligned}
\int_k\frac{k_M(k-p)_N}{k^2(k-p)^2}
={}&\left[
 -\frac{p^2g_{MN}}{4(3-2\epsilon)}
 -\frac{(1-\epsilon)p_Mp_N}{2(3-2\epsilon)}
 \right]
 \int_k\frac1{k^2(k-p)^2},\\
\int_k\frac{\hat k\cdot(\hat k-\hat p)}{k^2(k-p)^2}
={}&\frac{\epsilon p^2-(1-\epsilon)\hat p^2}
            {2(3-2\epsilon)}
 \int_k\frac1{k^2(k-p)^2}.
\end{aligned}
\tag{4}
\]

The symbol \(\int_k\) in (4) denotes the fully displayed measure in
(3), not a different regulator.  For example, the parameter ratio is

\[
\frac{\Gamma(2-\epsilon)^2/\Gamma(4-2\epsilon)}
     {\Gamma(1-\epsilon)^2/\Gamma(2-2\epsilon)}
=\frac{1-\epsilon}{2(3-2\epsilon)}.
\tag{5}
\]

The metric part follows from
\(\Gamma(\epsilon-1)=\Gamma(\epsilon)/(\epsilon-1)\).
Tracing (4) over all \(4-2\epsilon\) directions gives exactly
\(-p^2/2\) times (3).  Tracing only the hatted metric gives the second
line of (4).  In particular, the external \(\hat p^2\) term is not
zero when this graph is a subgraph of a higher-loop diagram.

## 3. Complete open two-point amplitudes

The one-loop two-point derivative of the original effective action for
\(\bar\phi_i(-p),\phi^j(p)\) is

\[
\boxed{
-\bar y^{imn}y_{jmn}
\frac{(3-\epsilon)\bar p^2+2\hat p^2}{2(3-2\epsilon)}
\frac{e^{\gamma_{\rm E}\epsilon}}{16\pi^2}
 \left(\frac{\mu^2}{p^2}\right)^\epsilon
 \frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}
      {\Gamma(2-2\epsilon)}.}
\tag{6}
\]

For \(\phi^i(-p),\phi^j(p)\), it is

\[
\boxed{
-\sum_{m,n}y_{imn}y_{jmn}
\frac{\epsilon\bar p^2+(2\epsilon-1)\hat p^2}
     {2(3-2\epsilon)}
\frac{e^{\gamma_{\rm E}\epsilon}}{16\pi^2}
 \left(\frac{\mu^2}{p^2}\right)^\epsilon
 \frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}
      {\Gamma(2-2\epsilon)}.}
\tag{7}
\]

The \(\bar\phi_i\bar\phi_j\) result is (7) with both tensors
replaced by \(\bar y^{imn},\bar y^{jmn}\).  The explicit sums in
these same-chirality expressions use the fixed hatted flavour identity
specified after (2).  A quadratic density with two identical scalar
species has half its displayed second functional derivative.

For \(\bar F_i(-p),F^j(p)\), the result is

\[
\boxed{
\frac{\bar y^{imn}y_{jmn}}2
\frac{e^{\gamma_{\rm E}\epsilon}}{16\pi^2}
 \left(\frac{\mu^2}{p^2}\right)^\epsilon
 \frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}
      {\Gamma(2-2\epsilon)}.}
\tag{8}
\]

The two original scalar Wick pairings give
\((1/2)^2\times2=1/2\).  Both external auxiliaries remain present.

For the fermions, the original spinor kinetic tensor is multiplied by
the same coefficient (8):

\[
-\frac{\bar y^{imn}y_{jmn}}2
(\bar\sigma^\mu)^{\dot a a}\bar p_\mu
\frac{e^{\gamma_{\rm E}\epsilon}}{16\pi^2}
 \left(\frac{\mu^2}{p^2}\right)^\epsilon
 \frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}
      {\Gamma(2-2\epsilon)}.
\tag{9}
\]

The indicated slots are \(\bar\psi_{\dot a i}(-p),\psi_a^j(p)\).
The full external spinor tensor remains.  The hatted internal numerator
between the two original opposite-chirality Yukawa blocks vanishes;
there is no hatted-slash term accompanying (9).

### Original graph enumeration and signs

There are 28 labelled two-vertex one-loop one-particle-irreducible
graphs before equivalent external assignments are combined.  Their
external species are precisely
\(F\bar F,\Psi\Psi,\phi\phi,\phi\bar\phi,
\bar\phi\bar\phi\).  The complete list is stored in the certificate.
The auxiliary/scalar loop in the mixed scalar output contains its actual
constant \(-1\) auxiliary propagator.  Its remaining integral is a
translated massless one-denominator tadpole and is zero in the original
massless dimensional prescription.

For the two fermion lines of the scalar graph, the two cross pairings
are evaluated explicitly:

\[
\langle\Psi_\alpha\Psi_\beta\Psi_\gamma\Psi_\delta\rangle_{\rm cross}
=-\langle\Psi_\alpha\Psi_\gamma\rangle
  \langle\Psi_\beta\Psi_\delta\rangle
 +\langle\Psi_\alpha\Psi_\delta\rangle
  \langle\Psi_\beta\Psi_\gamma\rangle.
\tag{10}
\]

Before inserting the routed second momentum \(-p-k\), the mixed
Yukawa numerator is \(-\bar k\cdot\bar l\), and each
same-chirality numerator is \(+\hat k\cdot\hat l\).  They yield
(6) and (7), respectively.  Thus the same-chirality result is a genuine
original Majorana contraction, not a value supplied by a Dirac diagram.

## 4. Pole counterterms and finite restoration

The scalar pole amplitudes from (6) and (7) are

\[
-\frac{\bar y^{imn}y_{jmn}}{16\pi^2\epsilon}
 \left(\frac{\bar p^2}{2}+\frac{\hat p^2}{3}\right),
\qquad
+\frac{\sum_{m,n}y_{imn}y_{jmn}}{96\pi^2\epsilon}\hat p^2.
\tag{11}
\]

Their minimal counterterms have the opposite signs.  Equations
(8) and (9) retain the ordinary pole coefficient
\(\bar y^{imn}y_{jmn}/(32\pi^2\epsilon)\) multiplying their
respective free kinetic terms.  Equations (11) are open subgraph data;
their hatted terms must be inserted before the outer loop is integrated.

For barred external momenta, the complete remaining finite quadratic
breaking is removed by

\[
\boxed{
\begin{aligned}
\delta\mathcal L^{(1)}_{\rm restore,quadratic}
=\frac1{16\pi^2}\bigg[&
\frac16\bar y^{imn}y_{jmn}
  \partial_\mu\bar\phi_i\partial^\mu\phi^j\\
&+\frac1{12}\sum_{m,n}y_{imn}y_{jmn}
  \partial_\mu\phi^i\partial^\mu\phi^j\\
&+\frac1{12}\sum_{m,n}\bar y^{imn}\bar y^{jmn}
  \partial_\mu\bar\phi_i\partial^\mu\bar\phi_j
\bigg].
\end{aligned}}
\tag{12}
\]

Here \(\mu\) is a barred spacetime index.  The finite extension in
(12) has no added homogeneous or evanescent finite term.  That convention
is stated because its insertion matters at higher loops.

After (12), the physical-momentum quadratic effective action is the
whole original free chiral-multiplet action multiplied by (8), with its
flavour indices open.  Consequently its ordinary off-shell Ward identity
holds with the original linear transformations.  This uses neither an
auxiliary equation of motion nor a fermion equation of motion.

For example, with arbitrary undotted supersymmetry parameter \(\xi^a\),
\(Q\phi^i=-i\sqrt2\xi^a\psi_a^i\).  The quantum quadratic
breaking before (12) is

\[
\frac{i\sqrt2}{96\pi^2}\xi^a\left[
\bar y^{imn}y_{jmn}
 \partial_\mu\bar\phi_i\partial^\mu\psi_a^j
+\sum_{m,n}y_{imn}y_{jmn}
 \partial_\mu\phi^i\partial^\mu\psi_a^j
\right].
\tag{13}
\]

The variation of (12) is exactly minus (13).  The free identity involving
\(F^i\) is independently checked for both independent \(\xi^a\)
and unrestricted four-momentum in the certificate.

## 5. Reproduction and scope

```bash
python stage30/chiral_quadratic.py --check
```

The 136 exact checks include original Majorana cross pairings,
barred/hatted mixed numerators, every external fermion tensor entry,
the exact parameter moment, open pole coefficients, off-shell Ward
cancellations, and an independent non-real symmetric flavour tensor.
All 28 original graph assignments are retained in
`chiral_quadratic.json`.

This is a direct calculation in the chosen BMHV continuation.  The
general finite-restoration procedure has precedents in
[Howe, Parkes and West, Physics Letters B 147 (1984) 409](https://doi.org/10.1016/0370-2693(84)91393-5).
The need to retain evanescent counterterms in higher-loop chiral
calculations is discussed in
[Bélusca-Maïto et al., JHEP 08 (2020) 024](https://arxiv.org/abs/2004.14398).
Neither source supplies the coefficients calculated above.

The companion [quartic calculation](chiral_quartic.md) supplies the
remaining four-scalar local restoring terms in this massless gaugeless
superpotential sector.  Composite-source matching, gauge interactions,
and physical-current normalization remain separate requirements.
