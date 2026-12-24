# Literal BMHV curvature Ward check: the quartic bulk defect

This closes the **bare one-loop primitive Ward identity** for the local
\(O_{F,d}=F^a_{MN}F_a^{MN}/4\) source into
\(\xi\,\bar\phi(p)\Psi_L(q)\) at order \(\hbar g^2\), with physical
nonexceptional \(p,q,\rho=p+q\) and the sterile-matter BMHV continuation.
It does not fix finite composite-source normalization in both schemes
or give the full physical \(s_1\). All propagators and signed action
insertions are the ones in the preceding calculations; in particular
\(D,B',F\) have not been eliminated.

Write \(a=k+p,\ b=q-k,\ u=k^2,\ t=\hat k^2,\ v=\bar k^2,\ h=d-4\),
\(c=a\cdot b,\ x=k\cdot p,\ y=k\cdot q,\ z=p\cdot q\).
Put \(P=\not p,\ Q=\not q,\ K=\bar{\not k},\ A=K+P,\ B=Q-K\), and
\(H=\hat{\not k}\). The full slashes of \(a,b,k\) are \(A+H,B-H,K+H\).
Strip \(\hbar g^2 C_R b_0\bar\xi(\cdots)\Psi_L\), \(b_0=i\sqrt2\).

## 1. Literal incoming minus literal outgoing, at generic momenta

Use the [generic strict-four-dimensional reconstruction](curvature-squared-incoming-fermion.md),
including the incoming ordinary fermion source, as a polynomial identity.
For the purpose of reducing the literal sum, define an *algebraic*
reference expression by putting full slashes into that polynomial
and retaining its numerical spin-contraction coefficients \(3,4\).
This is not a change of BMHV gamma rules or a regulated comparator.
Project the word onto its even-hat part only after expanding.
The reflection-odd pinched reference is
\[
 u[z-x-y+(P+Q)K-PQ].
\]
To restore the actual BMHV numerator, take the differences below.
The incoming scalar exchange uses full \(c\) and physical exterior
vectors and is unchanged. The incoming antifield term plus the
literal outgoing scalar-current numerator reduce jointly to
\(-2cPK+2(z-x)(AK+t)\), the same as their projected reference;
the \(+t\) here comes from the literal marked \((A+H)(B-H)\)
word. It must not be counted again as a separate outgoing avatar term.

The literal outgoing fermion-current numerator (with the common
outgoing minus still outside, so it enters the Ward sum with plus)
is \(-4c(v+x)+(BA-t)KA\). For the reference word use
\(\not a\not k\not a=2(u+x)\not a-a^2\not k\) before projection.
Their difference is
\[
 t[4c-2BA+BK-KA+u-p^2].
\]
The literal incoming ordinary fermion source is
\(P(2cK+BKA)\), with all arrows in the displayed spin word barred.
The difference from its projected reference is
\(t(PK-PQ+p^2)\); for instance
\(\not b\not k\not a=Q(\not k)P+u(Q-P-\not k)\).
Adding the two differences and using \(c=z+y-x-u\) gives
\[
 t[-3u+4y-2x+PQ-QK] .
\]
The ordinary scalar seagull has coefficient \(d-1\), not \(3\),
and supplies the additional \(huc\) in the common three-edge
denominator \(u\,a^2b^2\).
After the reference's reflection cancellation, this is the complete
literal incoming-minus-outgoing primitive numerator. There is no
four-dimensional nonlocal remainder; the terms left carry \(t\) or \(h\).

## 2. The extra bulk graph and why it is allowed

The previously computed [three bulk defect triangles](curvature-squared-bulk-matter-defect.md)
give \(t[-4u+4y-2x+PQ-QK]\) over the same three denominators.
They are not the whole bulk insertion: the original action is
even, but its Ward defect is odd. At one rigid ghost a **quartic
defect vertex can have both physical matter exteriors and both
vectors**, even though an ordinary quartic vertex in the outgoing
odd row cannot do so.

In fact the uncancelled metric term in the *positive* defect
\(\Delta_0=\tfrac12\{S_d,S_d\}_d\) is
\[
 b_0(\nabla_{\hat m}\bar\phi)\bar\xi\nabla^{\hat m}\Psi_L .
\]
After selecting the two connections, \((-ig)(+ig)=+g^2\); the
ordered color product is \(t^a t^b\) and becomes \(C_R\) at the
quadratic mark. Inserting the positive bulk defect as
\(-\Delta_0 O_{F,d}/\hbar\) on the source loop gives the same
negative marked-Hessian trace as for the ordinary scalar seagull.
There is one Wick pairing of the split vector covariance, with the
two source permutations already included in its Hessian. Thus the
quartic hatted metric contribution is
\[
  -\operatorname{tr}_{\mathrm{hat}}K(a,b)=h c+t,
  \qquad\text{on the denominator } a^2 b^2 .
\]
The curvature variation's quartic non-Abelian commutator is
annihilated by the color-diagonal quadratic mark \(f^{A BC}\delta_{BC}=0\).
The sterile kinetic defect has one free derivative on \(Z\) and
at most one connection; it cannot produce a second vector.
Neither the uneliminated auxiliaries nor the ghost vertices can
replace a transverse vector endpoint in this field projection.
Hence this is one additional graph, not a different representation
of any of the three bulk triangles.

The **difference of the two independently signed sides** is now
just the reference pinched reflection-odd integrand. The equality
is exact after integration at generic physical momenta, with \(d,h,t\)
held until after the tensor contractions. The finite counterterms
were not used as a matching condition.

## 3. Finite contribution before source renormalization

At fixed \(\rho^2>0\) use a two-denominator Feynman parameter
\(s\in[0,1]\), \(\Delta(s)=s(1-s)\rho^2\).
For \(I_j(\Delta)=\mu^{2\eta}\int d^d\ell/(2\pi)^d\,(\ell^2+\Delta)^{-j}\)
the hatted shift is zero and
\[
 \int\frac{d^d k\,\mu^{2\eta}}{(2\pi)^d}\frac{t+h c}{a^2 b^2}
 =\frac h2\int_0^1 I_1(\Delta(s))\,ds
   +\frac{h\rho^2}{2}\int_0^1 I_2(\Delta(s))\,ds .
\]
Indeed \(\int t=(h/d)\int\ell^2\) on the centered scalar integrand,
and \(\int\ell^2/(\ell^2+\Delta)^2=(d/2)I_1(\Delta)\).
The terms \(-a^2/2,-b^2/2\) in \(c\) give scaleless tadpoles in DR.
Using \(h=-2\eta\), the two terms tend separately to
\(+\rho^2/[6(4\pi)^2]\) and \(-\rho^2/(4\pi)^2\).
Their sum is \(-5\rho^2/[6(4\pi)^2]\), which is missed by dropping
the hatted rank-one part of the mark or using a four-dimensional trace.

Adding it to the bulk triangles gives the full direct **bulk**
primitive and, equivalently, the ordinary **incoming minus literal
outgoing** primitive:
\[
 -\frac{11}{6}p^2-2q^2-\frac73\,p\cdot q-\frac13PQ
\]
in the stripped units divided by \((4\pi)^2\).
The coefficient of \(\rho^2\) at fixed \(p^2-q^2,z,PQ\) is
\(-23/12\). If instead the outgoing avatar is barred, the separately
computed literal-minus-barred mark enters the incoming-minus-barred
result once, shifting this coefficient by \(-1/2\) to \(-29/12\).
Neither bare result includes the finite source maps that define a
cross-regulator \(s_1O_F\).

[Exact replay](replay-curvature-squared-literal-bmhv-ward.js) expands
the original literal Clifford words and checks the bulk cancellation
for 2,100 cases with nonorthogonal exterior vectors and independent
symbolic trace values \(h\).
