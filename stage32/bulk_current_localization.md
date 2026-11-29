# Explicit localization of the one-loop finite chiral bulk counterterms

This calculation supplies the derivative-of-parameter contribution of
the already calculated one-loop finite bulk restoration. It uses the
original off-shell fields at zero gauge coupling, arbitrary masses and
linear and cubic superpotential coefficients, and the original action
weight \(e^{S/\hbar}\). It does not replace the separate current/source
insertion calculation by a bulk counterterm.

The local parameter \(\varepsilon(x)\) below is the odd parameter of
the original selected generator \(Q_-\); it is distinct from the
dimensional regulator \(\epsilon\). Its order is always to the left.
The original transformations needed here are

\[
\delta_\varepsilon\phi^i=-i\sqrt2\,\varepsilon\psi_-^i,
\qquad
\delta_\varepsilon\bar\phi_i=0.
\tag{1}
\]

The bulk restoration in
[the complete one-loop superpotential calculation](../stage30/q3_massive_superpotential.md)
has derivative part

\[
\begin{aligned}
\delta\mathcal L^{(1)}_{\mathrm{restore,quadratic}}
=\frac1{16\pi^2}\Bigg[&
\frac16\bar y^{imn}y_{jmn}
\partial_\mu\bar\phi_i\partial^\mu\phi^j\\
&+\frac1{12}\sum_{m,n}y_{imn}y_{jmn}
\partial_\mu\phi^i\partial^\mu\phi^j\\
&+\frac1{12}\sum_{m,n}\bar y^{imn}\bar y^{jmn}
\partial_\mu\bar\phi_i\partial^\mu\bar\phi_j
\Bigg].
\end{aligned}
\tag{2}
\]

Here \(\mu\) is the original barred spacetime index. The explicit
same-chirality sums use the fixed flavour pairing of the original
Majorana continuation, exactly as in the bulk calculation. They are
not replaced by covariant complex-flavour contractions.

## 1. All derivative terms

The mixed term varies as

\[
\begin{aligned}
\delta_\varepsilon
\bigl(\partial_\mu\bar\phi_i\partial^\mu\phi^j\bigr)
={}&-i\sqrt2(\partial_\mu\varepsilon)
(\partial^\mu\bar\phi_i)\psi_-^j\\
&-i\sqrt2\varepsilon
(\partial_\mu\bar\phi_i)\partial^\mu\psi_-^j.
\end{aligned}
\tag{3}
\]

Both same-chirality scalar slots must be varied before combining
their symmetric flavour coefficients:

\[
\begin{aligned}
\delta_\varepsilon
\bigl(\partial_\mu\phi^i\partial^\mu\phi^j\bigr)
={}&-i\sqrt2(\partial_\mu\varepsilon)
\bigl[\psi_-^i\partial^\mu\phi^j
+(\partial^\mu\phi^i)\psi_-^j\bigr]\\
&-i\sqrt2\varepsilon
\bigl[(\partial_\mu\psi_-^i)\partial^\mu\phi^j
+(\partial_\mu\phi^i)\partial^\mu\psi_-^j\bigr],\\
\delta_\varepsilon
\bigl(\partial_\mu\bar\phi_i\partial^\mu\bar\phi_j\bigr)
={}&0.
\end{aligned}
\tag{4}
\]

Thus the complete coefficient of \(\partial_\mu\varepsilon\)
in the localized one-loop finite bulk action is

\[
\boxed{
-\frac{i\sqrt2}{6(16\pi^2)}
\left[
\bar y^{imn}y_{jmn}(\partial^\mu\bar\phi_i)\psi_-^j
+\sum_{m,n}y_{imn}y_{jmn}
(\partial^\mu\phi^i)\psi_-^j
\right].
}
\tag{5}
\]

In particular the same-chirality term has coefficient \(1/6\),
not \(1/12\). The factor two comes from the two distinct scalar
slots of (4), not from a fermion density convention. The barred
same-chirality counterterm contributes zero for this selected
generator.

The remaining derivative-sector bulk variation, the coefficient of
\(\varepsilon\), is exactly

\[
-\frac{i\sqrt2}{6(16\pi^2)}
\left[
\bar y^{imn}y_{jmn}(\partial_\mu\bar\phi_i)
\partial^\mu\psi_-^j
+\sum_{m,n}y_{imn}y_{jmn}
(\partial_\mu\phi^i)\partial^\mu\psi_-^j
\right].
\tag{6}
\]

Equations (5) and (6) therefore retain the entire variation of (2).
The bulk term (6) is required for restoration; it is not dropped
when recording the current insertion.

## 2. All mass and potential terms

The complete field-dependent finite potential is minus the ordered
matrix polynomial in equation (3) of the linked bulk calculation,
with

\[
W_{ij}=m_{ij}+y_{ijk}\phi^k,
\qquad
\bar W^{ij}=\bar m^{ij}+\bar y^{ijk}\bar\phi_k.
\tag{7}
\]

It has no differentiated scalar or auxiliary field. Its exact local
variation is consequently

\[
\delta_\varepsilon
\delta\mathcal L^{(1)}_{\mathrm{restore,potential}}
=-i\sqrt2\,\varepsilon\psi_-^i
\frac{\partial\,
\delta\mathcal L^{(1)}_{\mathrm{restore,potential}}}
{\partial\phi^i}.
\tag{8}
\]

The coefficient of every derivative of \(\varepsilon\) in (8)
is zero for each of the 256 original ordered mass/background words.
This is a direct chain rule, independent of commutativity of the
flavour matrices. The finite vacuum term is constant and its whole
variation is zero. The original linear superpotential coefficients
produce no extra finite one-loop bulk term. Thus no mass-dependent
or linear-superpotential addition to (5) is missing.

## 3. Momentum vertices and scope

Use the same Fourier convention as the original graph calculations,
\(\partial_\mu\phi(q)=iq_\mu\phi(q)\), and take both matter
momenta incoming. The exact coefficient of the ordered
\(\bar\phi_i(q)\psi_-^j(p)\) current vertex is

\[
\frac{\sqrt2}{6(16\pi^2)}\bar q^\mu
\bar y^{imn}y_{jmn}.
\tag{9}
\]

For \(\phi^i(q)\psi_-^j(p)\) it is

\[
\frac{\sqrt2}{6(16\pi^2)}\bar q^\mu
\sum_{m,n}y_{imn}y_{jmn}.
\tag{10}
\]

The current momentum is \(-p-q\); neither output momentum is set
to zero. There is no further identical-field factor in (9) or (10).
The open spinor is the original selected \(\psi_-\) slot. The
absence of a hatted momentum in these particular vertices follows
from the barred derivatives of the finite action (2); no continued
loop tensor is removed. All hatted pole counterterms and finite
continued amplitudes remain those of the original bulk packets.

For one multiplet (5) reads

\[
-\frac{i\sqrt2}{6(16\pi^2)}
\bigl[\bar y y(\partial^\mu\bar\phi)\psi_-
+y^2(\partial^\mu\phi)\psi_-\bigr].
\tag{11}
\]

This is the explicit localized **finite bulk-counterterm contribution**
to the current prescription. The quantum current also has its own
insertion graphs, strict pole terms and mixed current/composite
contacts. Moreover (2) by itself is not supersymmetry invariant:
its nonzero global variation restores a loop breaking. It is
therefore incorrect to call (5) a separately conserved current or
the full one-loop Noether-current correction. It is a calculated
input to that joint construction, with the sign fixed by (1)–(4).
