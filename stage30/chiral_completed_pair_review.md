# Independent check of the completed fermion-pair coefficient

This review checks the full off-shell flavour and antifield structure
of [the original calculation](chiral_completed_pair.md). It does not
replace its primitive BMHV graph calculation by a nilpotence ansatz.

The source factors have the original transformations

\[
\begin{aligned}
Q_0\bar\phi_i&=0,&
Q_0\phi^i&=-i\sqrt2\psi_-^i,&
Q_0\psi_+^i&=i\sqrt2F^i,\\
Q_0(\psi_+^i+i\sqrt2\bar F^{\ddagger i})
&=-i\sqrt2
(\bar\ell^i+\bar m^{im}\bar\phi_m+
\tfrac12\bar y^{imn}\bar\phi_m\bar\phi_n).
\end{aligned}
\tag{1}
\]

In particular the completed and uncompleted fermions have different
variations. The calculated local map is

\[
\begin{aligned}
&s_1[(\psi_+^i+i\sqrt2\bar F^{\ddagger i})
      (\psi_+^j+i\sqrt2\bar F^{\ddagger j})]_{g=0}\\
&=-\frac{i\sqrt2}{32\pi^2}
\sum_{m,n,k}y_{kmn}
\left[
(\bar m^{im}+\bar y^{rim}\bar\phi_r)
(m_{jn}+y_{\ell jn}\phi^\ell)
-
(\bar m^{jm}+\bar y^{rjm}\bar\phi_r)
(m_{in}+y_{\ell in}\phi^\ell)
\right]\psi_+^k.
\end{aligned}
\tag{2}
\]

The auxiliary part of its classical variation is exactly

\[
\begin{aligned}
\frac1{16\pi^2}\sum_{m,n,k}y_{kmn}
\left[
(\bar m^{im}+\bar y^{rim}\bar\phi_r)
(m_{jn}+y_{\ell jn}\phi^\ell)
-
(\bar m^{jm}+\bar y^{rjm}\bar\phi_r)
(m_{in}+y_{\ell in}\phi^\ell)
\right]F^k.
\end{aligned}
\tag{3}
\]

Its two-fermion part is

\[
-\frac1{16\pi^2}\sum_{m,n,k,\ell}y_{kmn}
\left[
(\bar m^{im}+\bar y^{rim}\bar\phi_r)y_{\ell jn}
-
(\bar m^{jm}+\bar y^{rjm}\bar\phi_r)y_{\ell in}
\right]\psi_-^\ell\psi_+^k.
\tag{4}
\]

Independently apply the already computed open source operation
to the classical partner in (1). Its auxiliary coefficient is
minus (3), together with

\[
-\frac1{16\pi^2}\sum_{m,n,k}y_{kmn}
\left[
(\bar m^{im}+\bar y^{rim}\bar\phi_r)
(\bar m^{jn}+\bar y^{sjn}\bar\phi_s)
-
(\bar m^{jm}+\bar y^{rjm}\bar\phi_r)
(\bar m^{in}+\bar y^{sin}\bar\phi_s)
\right]F^k=0.
\tag{5}
\]

The equality follows by \(m\leftrightarrow n\), using
\(y_{kmn}=y_{knm}\); it does not assume that two flavour matrices
commute. Its two-fermion coefficient is minus (4), with the
sign obtained by reordering \(\psi_+\psi_-\).
Thus both independent field-output types obey

\[
(Q_0s_1+s_1Q_0)
[(\psi_+^i+i\sqrt2\bar F^{\ddagger i})
 (\psi_+^j+i\sqrt2\bar F^{\ddagger j})]=0
\tag{6}
\]

in the stated local coefficient. Replacing the final \(\psi_+^k\)
in (2) by its completed combination removes (3), contradicting
this explicit cancellation for general masses and couplings.

The direct auxiliary-antifield audit agrees. The original
\(F\bar F\) self-energy bracket and the two-antiscalar contraction
in the classical partner have identical scalar propagators and
coefficient \((1/2)(1/2)2=1/2\). They cancel as complete nonlocal
kernels, including the spectator's \(\bar F^\ddagger\) term.
An explicit antifield term of the source has fewer than two dynamical
endpoints and cannot itself support an ordinary one-particle-irreducible
loop. The full original boson/auxiliary Gaussian inverse has zero
\(\bar\phi\bar\phi\) entry at \(F=\bar F=0\), which excludes a
separate scalar-background vacuum contraction in that spectator term.

Finally the primitive numerator uses only one hatted loop vector.
Its even Clifford powers are the full identity matrix, and an odd
constant-to-constant word is zero. With three original constant
endpoints and one open endpoint, this reduces the local numerator
without closing the output spinor. This argument has no implication
for an open subgraph at general external momentum; the nonzero
[finite ordinary gauge-source triangle](q2_pair_triangle_finite.md)
is retained separately.
