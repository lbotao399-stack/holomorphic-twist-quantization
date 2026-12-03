# BMHV incoming antifield source and an off-shell Ward diagnostic

**Follow-up:** the nonzero diagnostic in section 2 identified an omitted [incoming two-fermion source component](curvature-squared-incoming-fermion.md). The enlarged strict-four-dimensional numerator passes the generic Ward check. The antifield result in section 1 is unchanged.

Keep the literal full-dimensional \(O_{F,d}=F^a_{MN}F_a^{MN}/4\),
the sterile-partner BMHV matter prescription at \(d=4-2\eta\), and the
external physical momenta \(p,q\) of the
[finite-scale heat calculation](curvature-squared-finite-source-transport.md).
The exterior matter antifield \(\theta\) is conjugate to the barred
fermion component. As in the heat calculation, the \(s_0\theta\)
projection uses the **free BV variation**, not the on-shell condition.
The overall normalization after this variation is
\(\hbar g^2 C_R b_0\bar\xi(\cdots)\Psi_L\), \(b_0=i\sqrt2\).

## 1. Incoming antifield at generic transfer

Let \(a=k+p,\ b=q-k,\ P=\not p,\ Q=\not q\), with \(a,b,k\)
full-dimensional and with a bar on a loop slash restricting it to
the physical subspace. The two vector legs of the quadratic mark
attach to the ordinary scalar current and to the rigid
\(\theta\,s_\xi\bar\Psi\) connection, joined by a scalar spectator.
Separate full transversality kills mixed longitudinal endpoints.
The scalar current reduces to \(-2gp_M\); the rigid connection is barred,
and the physical free \(s_0\theta(q)\) is \(+iQ\Psi_L\).
The phases \(+ib_0g\) and \(+iQ\), together with the sign of the
scalar current, give the normalized numerator
\[
 2p_M K_{M\nu}(a,b)\bar\gamma^\nu Q
 =2[-(a\cdot b)PQ+(p\cdot b)\bar{\not a} Q].
\]
In particular the dot product is full-dimensional despite the barred
gamma at the connection. There is no ordinary \(Z\) interaction in
this graph: the spectator is scalar, and on the exterior antifield
variation an external hat derivative is zero.

Use normalized simplex measure \(d\sigma=2\,dx_1\,dx_2\) for
\(x_0+x_1+x_2=1\), \(x_i\ge0\), with slots on \(k,a,b\).
Define
\[
\begin{aligned}
 \Delta&=x_0x_1p^2+x_0x_2q^2+x_1x_2(p+q)^2,\\
 \alpha&=(1-x_1)p+x_2q,\qquad \beta=x_1p+(1-x_2)q,\\
 I_n(\Delta)&=\mu^{2\eta}\int\frac{d^d\ell}{(2\pi)^d}(\ell^2+\Delta)^{-n}.
\end{aligned}
\]
Under the shift \(a=\ell+\alpha,\ b=-\ell+\beta\), the even
loop numerator has a centered degree-two term
\(2(1-1/d)\ell^2 PQ\) by full-dimensional angular contraction.
The constant is
\(2[-\alpha\cdot\beta\,PQ+(p\cdot\beta)\not\alpha Q]
=2x_2[(p\cdot\beta)q^2-(q\cdot\beta)PQ]\).
Using \(\int\ell^2(\ell^2+\Delta)^{-3}=(d/4)I_2(\Delta)\),
the exact primitive in dimensional regularization is
\[
 \int d\sigma\left[
  \frac{d-1}{2} I_2(\Delta)\,PQ+
  2x_2 I_3(\Delta)\big[(p\cdot\beta)q^2-(q\cdot\beta)PQ\big]\right].
\]
The pole has coefficient \(3PQ/2\) in units \((4\pi)^{-2}\);
the finite \(I_3\) term is not dropped.

As a local scheme check, the angular multiplier has derivative
\(2/d^2\) at fixed radial integral, giving a shift \(-1/4\) in DR
on the \(1/\eta\) pole relative to a strict four-dimensional
numerator. The first exterior derivative of the three heat profiles
cannot affect this degree-two UV jet because two exterior powers
are already present. In the [previous infinite-upper-time radial
convention](curvature-squared-outgoing-matter-source.md), the
ordinary heat-minus-BMHV difference is therefore
\((1/4-3H_3/2)PQ/(4\pi)^2\), \(H_3=\gamma_E+1+\log 3\).
This is an incoming source component; it is not a bulk evanescent
insertion or an outgoing avatar change.

## 2. An independent test before claiming the generic Ward identity

The above graph supplies a required off-shell pole term. The local
pole and heat conversions do not by themselves establish the full
generic-transfer Ward identity of the assembled primitive kernels.
The following exact diagnostic isolates that distinction.

In the strict-four-dimensional **numerators**, analytically
continue the loop momentum to the three-propagator cut
\(k^2=a^2=b^2=0\), with \(p^2=q^2=1,\ p\cdot q=0\).
Then \(p\cdot k=-1/2,\ q\cdot k=1/2,\ a\cdot b=1\).
Take the parity-even transverse average on this cut (terms with one
transverse slash vanish; the two-transverse dependence in the words
below is only through its squared length).
Write \(K=\not k,\ A=P+K,\ B=Q-K\). On the cut
\(A K A=-A\), while the averaged \(AB\) and \(BA\) are both the identity.
The existing *primitive* numerator list gives

| Term | Value on the averaged cut |
|---|---:|
| Incoming scalar exchange | \(-1\) |
| Incoming antifield followed by \(s_0\theta\) | \(1/2-3PQ/2\) |
| \(N_S\) (minus the outgoing scalar-current amplitude) | \(PQ\) |
| \(N_F\) (minus the outgoing fermion-current amplitude) | \(1\) |
| Incoming seagull, rewritten with the third denominator | \(0\) |

Thus the listed incoming minus outgoing primitives have averaged
cut \((1-PQ)/2\), not zero. The seagull has no three-propagator cut,
and local counterterms or finite local BMHV evanescent residues cannot
change this four-dimensional diagnostic. At the stated kinematics
the Gram determinant of \(p,q\) is nonzero, so the transverse average
tests the scalar triangle component rather than a degenerate bubble
kinematic limit. This is a test of the **listed primitive kernels**
only. It is not a claim of a physical Ward violation: one must audit
exact Fourier routing and the source/leg transport in the full
off-shell identity before deciding whether a numerator or the
identification of the primitive sum needs correction. No matching
coefficient for the full \(s_1\) is inferred by enforcing equality.

[Exact Clifford replay](replay-curvature-squared-bmhv-antifield.js)
uses \(K=(-P+Q\pm J)/2\) with \(J^2=-2\) and \(J\) anticommuting
with \(P,Q\). All three on-cut propagator equations and the individual
nonzero contributions are checked without numerical integration.
