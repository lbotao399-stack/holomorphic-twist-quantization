# Finite BMHV–Costello source matching for the curvature-to-matter Ward row

This matches the one-loop \(O_F=F^a_{\mu\nu}F_a^{\mu\nu}/4\) primitive
with exterior \(\xi\,\bar\phi(p)\Psi_L(q)\), at \(\hbar g^2\) and
generic physical \(p,q,\rho=p+q\). The comparison keeps the same tree BV
coordinates, standard gauge, and matter representation as the two
direct calculations, with the literal outgoing BMHV avatar. Use the
original-edge heat propagators with upper time infinity at fixed
nonexceptional momenta for the ordinary source maps. Define
\(P=\not p,\ Q=\not q,\ z=p\cdot q,\ H_j=\gamma_E+1+\log j\)
in the preceding radial subtraction convention. Strip the same
\(\hbar g^2 C_R b_0/(4\pi)^2\) and exterior row and column as before.

## 1. The ordinary incoming fermion source, independently matched

Start with [the signed fermion source triangle](curvature-squared-incoming-fermion.md),
\(N=P[2cK+BKA]\). Put \(a=k+p,\ b=q-k,\ c=a\cdot b,\ u=k^2,\ 
v=\bar k^2,\ x=k\cdot p,\ y=k\cdot q\).
The slashes \(K=\bar{\not k}, A=K+P, B=Q-K\) are physical even in DR.
For \(W=PQ-p^2\), the degree-one and degree-two numerator pieces are
\[
 N_1=-(2u+v)PK,\qquad N_2=2(y-x)PK+vW.
\]
They follow by multiplying \(BKA=QKP+v(Q-P-K)\).
There is no degree-zero term. The degree-one denominator jet relative
to \((u+M^2)^{-3}\), with a common positive auxiliary infrared mass
\(M\) on all three denominators, is \(2(y-x)/(u+M^2)\).
Angular contraction of \(N_2\) and this denominator jet on \(N_1\)
then gives
\[
 \frac{W}{(u+M^2)^3}
 \left[\frac6d u-\left(\frac4d+\frac{12}{d(d+2)}\right)
                         \frac{u^2}{u+M^2}\right].
\]
Here \(\langle v k_i k_j\rangle=6u^2\delta_{ij}/[d(d+2)]\)
for physical \(i,j\). The logarithmic angular coefficient is
\(2(d-4)/[d(d+2)]\). Its DR finite residue is \(-W/6\).
The common four-dimensional integrable mass remainder
is \(+(3/2)M^2 u W/(u+M^2)^4\); its radial integral is \(+W/2\),
since \(M^2\int_0^\infty u^2(u+M^2)^{-4}\,du=1/3\).

On the heat side the first derivative of the three **original**
profiles multiplies \(N_1\) by \(2\epsilon(y-x)\).
At four dimensions this gives \(-W/2\) after integration:
its leading angular density is \(-3\epsilon W/(2u)\) times
\(e^{-3\epsilon u}\), with radial measure \(u\,du\).
There is no common radial logarithm because its coefficient is zero.
Thus DR gives \(+W/3\), heat gives zero in this auxiliary Taylor test,
and the local ordinary heat-minus-DR difference is
\[
 -W/3=(p^2-PQ)/3.
\]

For an independent derivation, use the times \(t_i=\lambda x_i\)
in the positive simplex \(\sum x_i=1\), with
\(m=-x_1p+x_2q\) the shift and \(d\sigma=2\,dx_1dx_2\) the normalized
measure. In DR the even quadratic loop term linear in the centered
\(\ell^2\) is \([6W-(2d+10)P\not m]\ell^2/d\).
Indeed the part from \((2u+v)K\) is
\([2(d+2)+6]\ell^2\not m/d\), while the two terms of \(N_2\)
provide \(2W\ell^2/d\) and \(4W\ell^2/d\).
The constant centered numerator begins beyond exterior degree two,
and the external shift in the mass likewise cannot enter this jet.
The radial integration gives
\([6W-(2d+10)P\not m] I_2(M^2)/4\).
On the simplex \(\langle P\not m\rangle=W/3\), so the coefficient
is \((4-d)W/6\), giving \(+W/3\).

On the heat simplex, before averaging the scale integral is
\((3W-9P\not m)\int_{\epsilon/\min_i x_i}^{\infty}
e^{-M^2\lambda}d\lambda/\lambda\) in the unnormalized simplex measure.
At each \(\lambda\), the cutoff subdomain is permutation-symmetric
and hence averages \(P\not m\) to \(W/3\). This proves the heat jet
zero directly, not by discarding the profile derivative.
The auxiliary mass is for extracting the local scheme difference:
after removing the common large-loop Taylor terms, the difference
of finite remainders vanishes by UV integrability and convergence
near the separated massless singularities at fixed physical \(p,q\).
It is not an infrared modification of the computed off-shell source.

## 2. Match all source components before comparing the direct Ward rows

The ordinary heat-minus-BMHV local polynomials at fixed tree fields
are as follows. Each row is independent of the direct cut comparison.

| Source graph or component | Polynomial |
|---|---|
| [Incoming scalar seagull and exchange](curvature-squared-local-scalar-source.md) after the exterior scalar variation | \((17/8-3H_2/2)\rho^2-(1/2-3H_3)z\) |
| [Incoming antifield](curvature-squared-bmhv-antifield-source.md) after its free BV variation | \((1/4-3H_3/2)PQ\) |
| Incoming fermion bilinear after the barred fermion variation | \((p^2-PQ)/3\) |
| [Outgoing ordinary barred avatar](curvature-squared-outgoing-matter-source.md) | \(-(1/6+3H_3/2)(p^2+q^2)+7z/12-(3/4+3H_3/2)PQ\) |
| [Literal minus barred outgoing in BMHV](curvature-squared-evanescent-matter-source.md) | \(-3p^2/4-q^2/4+z/4-PQ/2\) |

The heat-minus-**literal** outgoing difference is the fourth row
**minus** the fifth. Take the sum of the three incoming rows minus
that literal outgoing difference (the sign of \([s,\zeta]\)).
The common radial constants drop out, leaving
\[
 \mathcal{M}=
 \left(\frac{47}{24}+\frac32\log\frac32\right)\rho^2
 -\frac1{12}(p^2-q^2)-\frac12 z+\frac16PQ .
\]
A separate direct comparison uses the
[canonical direct heat cut](curvature-squared-canonical-heat-cut.md)
and the [literal BMHV bulk primitive](curvature-squared-literal-bmhv-ward.md).
Their difference gives exactly \(\mathcal{M}\) on all four tensors.
Thus the direct difference is accounted for by the computed finite
incoming and outgoing source transport, with no need to fit
another finite degree-two source term to the Ward check.
No external Dirac equation is used in the matching.

For the relevant degree-zero term, the ordinary incoming heat seagull
has \(-3/(2\epsilon)\) and the outgoing ordinary triangles \(-1/\epsilon\)
in the same stripped units. Neither incoming antifield nor incoming
fermion transport adds a degree-zero term. The source commutator
therefore carries \(-1/(2\epsilon)\), the power term of the direct
heat representative; its DR counterpart is scaleless.
The stated finite normalization subtracts that divergence with zero
finite relevant term. The logarithmic scheme matching above is separate
from this convention.

This closes the fixed-coordinate regulator matching of this
\(\hbar g^2\), zero-exterior-vector projection. The contact derivation
of the bulk action does not contribute here because varying \(O_F\)
as a function of \(V\) leaves a vector slot. Accordingly this does not
fix bulk contacts in other projections or the whole renormalized
untwisted \(s_1\). In particular it does not establish quantization–twist
commutation beyond this check or compute \(s_2\).

[Replay](replay-curvature-squared-finite-matching.js) compares the
independently derived source and direct results as exact rational
coefficients with separate logarithm symbols.
