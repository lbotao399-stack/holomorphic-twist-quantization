# First one-exterior-vector box: incoming fermion source, spectator emission

Compute the incoming \(O_F=F^b_{MN}F_b^{MN}/4\) source with exterior
\(\bar\Psi(p),V_\lambda^a(r),\Psi_L(q)\), at order \(\hbar g^3\).
The exterior vector sits **between** the two marked legs on the
matter spectator. This is a four-propagator box, not a shorthand for
covariantizing the zero-vector source. Consider the same sterile-matter
BMHV prescription (\(d=4-2\eta\)) and physical standard Costello gauge as
in the [zero-vector comparison](curvature-squared-finite-matching.md).
All exterior momenta and \(\lambda\) are physical. The source carries
\(-\rho\), \(\rho=p+r+q\), with fixed generic momenta; a convenient
nonexceptional choice makes the four propagator singularities distinct.
Keep the off-shell auxiliaries. Separate transversality of the two
marked slots excludes ordinary \(VD,VB'\) endpoints here.

## Fourier routing and signed ordinary graph

Let the two matter momenta in order from left to right be \(k\) and
\(\ell=k-r\), with ordered contractions
\(\Psi(k)\bar\Psi(-k)\) and \(\Psi(\ell)\bar\Psi(-\ell)\).
The vector momenta entering the mark are \(a_1=k+p,\ a_2=q+r-k\).
Write \(K=\bar{\not k},\,L_s=\bar{\not\ell}\),
\(u=k^2,\ u_\ell=\ell^2,\ v=\bar k^2\).
The signed coefficient of this box in the source-map convention is
\[
 -i\hbar g^3\,\bar\Psi(p)
 \left(\sum_b t^b t^a t_b\right)
 \int\frac{d^d k}{(2\pi)^d}\,
 \frac{\mathcal{B}_\lambda(k)}{k^2\ell^2 a_1^2a_2^2}\,
 \Psi_L(q),
 \qquad
 \mathcal{B}_\lambda
 =K_{MN}(a_1,a_2)\bar\gamma^M K\bar\gamma_\lambda L_s\bar\gamma^N .
\]
Here \(K_{MN}(a_1,a_2)=-(a_1\cdot a_2)\delta_{MN}+(a_2)_M(a_1)_N\)
is the literal marked Hessian; the currents and matter slashes are
barred, but the dot product and all denominators are full-dimensional.
The factor \(-i\) can be obtained by splitting once the matter
covariance of the [incoming triangle](curvature-squared-incoming-fermion.md):
the old \(+i\) is multiplied by the negative first variation of the
inverse kinetic operator, \(-S_0(ig V_\lambda^a t^a\bar\gamma^\lambda)S_0\).
The current \(+i\) and the new propagator numerator \(-i\) multiply to
plus, so this adds precisely the minus. Equivalently the four-vertex
connected Wick coefficient has sign minus, three current phases give
\(-i\), and two fermion covariances give \(-1\). The open chain has no
closed fermion sign and the symmetrized two-vector Hessian already
includes the two marked assignments.

For a simple gauge factor and a fixed irreducible matter block,
\[
 \sum_b t^b t^a t_b=(C_R-C_A/2)t^a
\]
by \( [t^b,[t_b,t^a]]=C_A t^a\) and \(t^bt_b=C_R I\).
Otherwise keep the ordered expression with the source pairing.
This ordering applies to the middle current only. The topology with
an exterior vector on a three-gluon vertex, and the triangle with an
exterior vector at a cubic curvature mark (both genuinely non-Abelian),
are separate. So are source-map terms in other exterior species, the
outgoing rigid descendant, and the one-loop bulk contact bracket.

## Finite local box term

The logarithmic UV jet has exterior degree zero. At this degree write
\(a_1=k,\ a_2=-k,\ \ell=k\) **in the UV numerator and denominator
coefficient only**, not in the original massless amplitude.
Using \(\sum_{\mu=1}^4\gamma^\mu K\gamma_\lambda K\gamma_\mu
=-2K\gamma_\lambda K\), the numerator of the jet is
\[
 \mathcal{B}_\lambda^{(0)}
 =-2uK\bar\gamma_\lambda K-v^2\bar\gamma_\lambda
 =(2uv-v^2)\bar\gamma_\lambda-4u\,\bar k_\lambda K .
\]
On the \(d\)-dimensional sphere,
\(\langle v\rangle=4u/d,\ 
\langle v^2\rangle=24u^2/[d(d+2)],\
\langle\bar k_\lambda K\rangle=u\bar\gamma_\lambda/d\).
The angular factor after removing \(u^2\bar\gamma_\lambda\) is
\(4(d-4)/[d(d+2)]\). It kills the logarithmic pole of the full
box but is not zero before multiplying it. In a common positive
infrared mass control the radial factor is
\[
 \int\frac{d^d k}{(2\pi)^d}\,\frac{u^2}{(u+M^2)^4}
 =\frac{d(d+2)}{24}\, I_2(M^2),\qquad
 I_2(M^2)=\int\frac{d^d k}{(2\pi)^d}(u+M^2)^{-2}.
\]
Consequently the unsigned box integral has finite local DR contribution
\((d-4)I_2/6\to-\bar\gamma_\lambda/[3(4\pi)^2]\).
The strictly four-dimensional heat angular coefficient is identically
zero, even with all four original-edge time profiles; differentiating
a profile cannot contribute to the degree-zero jet. At fixed generic
momenta the difference after this jet is absolutely UV integrable
and common after removing the regulators. Thus the **ordinary
heat-minus-BMHV** local box map is
\[
 -\frac{i\hbar g^3}{3(4\pi)^2}\,
  \bar\Psi(p)\left(\sum_b t^b t^a t_b\right)\bar\gamma_\lambda\Psi_L(q)
  \,V^a_\lambda(r).
\]
It would be incorrectly zero if the BMHV spin numerator were angularly
averaged in four dimensions before taking the residue. Acting on the
left exterior by \(s_\xi\bar\Psi(p)=-ib_0\bar\phi(p)\bar\xi P\)
therefore supplies the incoming derivative tensor
\(-\hbar g^3 b_0\,\bar\phi\bar\xi P\bar\gamma_\lambda\Psi_L V^a_\lambda
(\sum_b t^b t^a t_b)/[3(4\pi)^2]\), with that color operator acting
between the matter fields. This is not the other contribution from
the **connection** in \(s_\xi\bar\Psi\) acting on the zero-vector
incoming fermion map.

For use at generic momenta, the unsigned heat integral also has an
exact original-edge proper-time form. Let \(d_i=0,-r,p,-(q+r)\), the
shifts in the four squared denominators. Set \(U=\sum_i t_i\),
\(m=-\sum_i t_i d_i/U\),
\(\Delta=\sum_i t_i d_i^2/U-m^2\).
With \(t_i\in[\epsilon,L]\) (or \(L=\infty\)) the integrand after Gaussian
integration is
\[
 (4\pi)^{-2} U^{-2}e^{-U\Delta}
 \left[\mathcal{B}_\lambda+
 \frac{\partial_k^2\mathcal{B}_\lambda}{4U}
 +\frac{(\partial_k^2)^2\mathcal{B}_\lambda}{32U^2}\right]_{k=m}.
\]
This expression is exact since the polynomial has degree at most four.
No summation to a complete nonlocal Ward row is claimed.

## Original longitudinal contraction for subsequent diagram checks

Let \(R=\not r\). Since the two spectators have the same hat momentum
\(t=\hat k^2=\hat\ell^2\), the exact contraction of the **middle**
current is
\[
 \frac{K R L_s}{u u_\ell}
  =\frac{L_s}{u_\ell}-\frac{K}{u}
   +\frac{t R}{u u_\ell}.
\]
The first two terms pinch opposite spectator denominators; at the
level of a heat integrand their original profiles still multiply the
terms. The last term is specifically a BMHV contact carrier and must
not be discarded in a comparison with non-Abelian vector and ghost
attachments. None of these terms fixes the transverse Ward tensors
of the full one-vector row.

[Replay](replay-curvature-squared-vector-spectator-box.js) verifies
both the centered tensor and longitudinal numerator identity in
3,600 exact Clifford checks.
