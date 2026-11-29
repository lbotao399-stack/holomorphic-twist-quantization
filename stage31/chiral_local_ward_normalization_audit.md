# Independent normalization audit of the local chiral bilinear block

This audit concerns the massless, zero-gauge-coupling coefficient
\(y^3\bar y\), using the original off-shell fields and both open
Majorana output indices. It checks the complete ordinary-source and
actual-partner results without repeating their passed loop integrals.

## 1. Exact sum and Grassmann sign

The nonzero local scalar-row entries in the
[complete ordinary table](chiral_ordinary_complete.md) sum, for one
chiral multiplet, to

\[
\frac1{12}+\frac1{27}+\frac4{72}-\frac1{12}
+\frac16+\frac1{24}+\frac1{12}+\frac14
=\frac{137}{216}.
\tag{1}
\]

The entries with an explicit external hatted slash do not contribute
to this local tensor coefficient. Their full continued amplitudes
remain separately retained in the ordinary table.

The original transformations give

\[
\begin{aligned}
Q_0(\phi\psi_+)
&=(-i\sqrt2\psi_-)\psi_++\phi(i\sqrt2F)\\
&=i\sqrt2(\psi_+\psi_-+\phi F).
\end{aligned}
\tag{2}
\]

Thus both displayed ordinary terms have positive coefficient
\(137/216\). There is no additional identical-fermion factor
on the ordered density \(\psi_+\psi_-\).

The [complete actual partner](chiral_partner_sources.md) has three
canonical flavour tensors. Each has local two-Majorana vertex
coefficient \(i\sqrt2/4\), in units
\(\bar y y^3/(16\pi^2)^2\), multiplying the full matrix
\([C_d(1+\gamma_5)/2]_{\alpha\beta}\). Passing to its density
gives \(3(1/4)(1/2)=3/8\). The partner is subtracted in the Ward
recovery. Therefore the calculated ordinary-plus-partner density is

\[
\boxed{
\frac{i\sqrt2\bar y y^3}{(16\pi^2)^2}
\left[
\frac{137}{216}(\psi_+\psi_-+\phi F)
-\frac38\Psi^\alpha
 \left(C_d\frac{1+\gamma_5}{2}\right)_{\alpha\beta}
 \Psi^\beta
\right].
}
\tag{3}
\]

The complete charge matrix in (3) is not identified with the
rank-one source/ghost tensor.

## 2. Composed local lower operation

For the lower \(\psi_+\psi_-\) source, the only irreducible
one-loop action pool has one holomorphic and one antiholomorphic
Yukawa vertex. There are 16 original contractions: two choices
assigning the ordered external outputs to the two Yukawa vertices,
two choices at each external Majorana slot, and two assignments
of the source slots to the vertices.

One source leg then carries a hatted slash and the other a barred
slash. At output momenta \((0,p)\), the exact loop integral
multiplied by the two open Clifford rows is

\[
\left(\frac{e^{\gamma_E}\mu^2}{4\pi}\right)^\epsilon
\int\frac{d^{4-2\epsilon}k}{(2\pi)^{4-2\epsilon}}
\frac{\hat k_M\overline{(k+p)}_{\mu}}
     {(k^2)^2(k+p)^2}.
\]

Its exact value is

\[
-\frac{e^{\gamma_E\epsilon}\mu^{2\epsilon}}{16\pi^2}
\frac{\Gamma(1+\epsilon)\Gamma(1-\epsilon)^2}
 {2(1-2\epsilon)\Gamma(1-2\epsilon)}
\frac{\hat p_M\bar p_{\mu}}{(p^2)^{1+\epsilon}}.
\tag{4}
\]

The opposite placement of barred and hatted factors has the same
scalar coefficient. The mixed Gaussian covariance vanishes because
\(\bar g\hat g=0\); its shifted means give (4). Its coefficient
is finite, with value \(-1/2\). It has no local term without an
external hatted momentum. This is not a zero for the complete
continued two-output tensor.

The lower \(\phi F\) and \(\bar\phi F\) sources give no
irreducible graph in either requested bilinear output. An external
auxiliary field at the lower source leaves only one dynamical
connection there; the alternative attachment places both requested
outputs at a vertex with only one internal connection. Both are
bridges. The other pools fail scalar or auxiliary species balance.
A retained one-field evanescent lower source has at most one
internal connection and is likewise a bridge in every connected
graph. A finite quadratic insertion alone also yields a bridge.

## 3. Bulk brackets: established exclusion and remaining normalization

The original gaugeless off-shell supersymmetry-antifield vertices
have one dynamical leg. They therefore have no ordinary irreducible
loop correction. The explicit source term with
\(\bar F^\ddagger\) has the same one-leg property. The calculated
one-loop bulk restoration is antifield independent. These facts
exclude the \((\Gamma^{(1)},R^{(1)}\mathcal O)\) bilinear block
in the inherited one-loop prescription.

They do not, by themselves, calculate every possible **finite
two-loop restoring antifield counterterm** in
\((\Gamma^{(2)},\mathcal O)\).

The \(\phi F\) output is nevertheless protected. Differentiating
the explicit \(\bar F^\ddagger\) source leaves its spectator
\(\bar\phi\). Differentiating the source fermion also leaves
\(\bar\phi\). A variation of the remaining source antiscalar
can produce a fermion at renormalizable dimension, yielding two
fermions, not \(\phi F\). Consequently none of these bulk terms
changes the coefficient

\[
\boxed{
\frac{137i\sqrt2\bar y y^3}{216(16\pi^2)^2}\phi F.
}
\tag{5}
\]

For the two-Majorana output there is a genuine normalization issue.
A local term containing the antiscalar antifield, the rigid ghost,
and one original Majorana field has the allowed dimension. A finite
canonical change generated by the integrated local functional
\(\int\bar\phi^\ddagger\phi\) exhibits the issue explicitly:
its antibracket with the original action contains
\(\bar\phi^\ddagger Q_0\phi\), together with its required
field and antifield completion. It preserves the master equation
as a canonical change but changes the transformation assigned to
the original antiscalar. Holding the original source fixed, its
bulk-source bracket changes the \(\psi_+\psi_-\) coefficient.
It does not change (5).

Setting independent homogeneous finite canonical changes to zero
removes that independently selectable freedom. It does not
calculate whether the particular two-loop symmetry-restoring
solution requires such an antifield term. The existing complete
one-loop restoration does not establish an all-orders statement
that the original antifield action remains unchanged.

Accordingly, (3) is the exact ordinary-plus-partner contribution,
and the local composed lower term supplies no correction to it.
Calling its entire two-Majorana part the completed restored Ward
operation additionally requires a verified classical-linear
antifield normalization at two loops, or the explicit remaining
restoring-antifield calculation. Equation (5) does not require this
additional assumption. Neither statement identifies the normalized
physical Noether charge.
