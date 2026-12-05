# Canonical heat cut of the curvature-squared source into matter

This note computes the primitive class-(a) term of the untwisted, off-shell
\(O_F=F^a_{\mu\nu}F_a^{\mu\nu}/4\) row with exterior
\(\bar\phi(p),\Psi_L(q),J_F(-p-q)\) and the manuscript's chosen chiral
rigid ghost \(\xi\). Work at order \(\hbar g^2\); use the \(\sigma=1\)
standard gauge, four-component spinor conventions, and original-edge
proper times. Write \(\rho=p+q,\ P=\not p,\ Q=\not q,\ b_0=i\sqrt2\),
and \(t^a t_a=C_R I\) on the exterior matter representation. The
normalization below strips \(\hbar g^2 C_R b_0/(4\pi)^2\) and places
\(\bar\xi\) and \(\Psi_L\) on the extremities of each spin matrix.

## Endpoints and sign

The marked Hessian is \(K_{\mu\nu}(a,b)=-(a\cdot b)\delta_{\mu\nu}+b_\mu a_\nu\).
Both marked ends are internal. The two cubic vertices have one exterior
matter field each. A cubic mark and one cubic bulk vertex would require a
matter exterior at the mark, which is absent. A single quartic bulk
vertex cannot supply the indicated two matter exteriors and two vector
ends at this rigid degree. The \(VD\) and \(VB'\) ordinary covariances
at the mark vanish by separate transversality; \(Vc'^\ddagger=0\)
in this gauge. The surviving ordinary marked legs are both \(VV\).
A canonical cut ending at the mark would require \(V^\ddagger\) on
one cubic bulk vertex. Its gauge interaction contains no matter
exterior, and rigid \(s_\xi V\) is free-linear. In particular the free
quadratic rigid vertices are already in the free differential, which
commutes with the standard gauge fixing at this \(\xi\). They are not
additional insertions in this census.

For a cut between the two bulk terminals the marked \(VV\) legs require
a vector slot on each vertex. With exterior \(\bar\phi\) the rigid
covariant-derivative vertex of \(s_\xi\bar\Psi\) supplies a conjugate
fermion antifield slot. Its partner is the ordinary matter vector
current with exterior \(\Psi_L\). No scalar antifield partner occurs:
the scalar transformation is already free-linear. With exterior
\(\Psi_L\), the rigid \(F\)-antifield connection, where present, cannot
pair with the scalar current's ordinary scalar slot; nor does any
ghost cut match both physical exterior fields and the rigid degree.
No superpotential vertex supplies the needed vector slot.

For the sign, write the selected odd barred matter component as
\(\chi\), with even antifield \(\theta\), and the corresponding action
terms as \(\theta R\) and \(\chi A\), where \(A\) carries the exterior
odd matter spinor at the right. In the flipped bracket
\(\{\theta,\chi\}=+1\), so \(s_\xi\chi=R\).
The tree substitutions on the two vector legs have a common sign per
vertex, which squares to plus. Their cross term is ordered as
\((\chi A)(\theta R)\). The selected cut is
\(-\partial_{\theta}\partial_{\chi}(\chi A\theta R)=-RA\).
The two marked assignments give the Hessian, not an extra orientation
factor; the open matter current is linear in the barred component.

The signed substitution \(RA\) before applying the minus is fixed by
the Majorana kinetic variation
\(-b_0(\nabla_\mu\bar\phi)\bar\xi\gamma^\mu\gamma^\nu\nabla_\nu\Psi_L\)
in the [physical vector Ward projection](rigid-field-only-vector-restoration.md).
Taking the connection in each derivative gives
\((-ig)(+ig)=+g^2\) with the ordered product \(t^a t^b\).
Thus the signed numerator **after** the cut, with \(g^2 C_R b_0\)
stripped, is
\[
 M=K_{\mu\nu}(a,b)\gamma^\mu\gamma^\nu=-4a\cdot b+\not b\not a .
\]
This uses the field–antifield parity of the [component BV kernel](../../stage22/split-wick-rules.tex),
not a sign inferred by comparing to BMHV.

## Gaussian integral and local jets

Use \(a=k+p,\ b=q-k\); the cut line carries \(k\).
For cut time \(\ell\) and ordinary times \(t_1,t_2\), define
\(u=\ell+t_1+t_2,\ m=(-t_1p+t_2q)/u\),
\(\alpha=m+p,\ \beta=q-m\), and \(E=t_1p^2+t_2q^2-u m^2\).
The exact Gaussian integral for this coefficient is
\[
 \int dt_1dt_2\,u^{-2} e^{-E}
 \big(6/u-4\alpha\cdot\beta+\not\beta\not\alpha\big).
\]
Indeed the centered covariance is \(\delta_{\mu\nu}/(2u)\); the scalar
\(4k^2\) and Clifford \(-\not k^2\) in the numerator leave \(6/u\).
The finite-scale cut has \(\ell=L,\ t_i\in[0,L]\) after removing the
lower cutoff at fixed \(L\).

For both prescriptions let \(x,y,s\) denote the three times scaled
by \(L\) (finite scale) or by \(\epsilon\) (direct UV), and put
\(U=s+x+y,\ z=p\cdot q\). The mean vector numerators are
\((s+y)p+yq\) and \(xp+(s+x)q\). The scaled exponential's quadratic
form is \((sx p^2+sy q^2+xy\rho^2)/U\). Combining the constant
numerator times the degree-two exponential with the mean products,
and using \(QP=2z-PQ\), the degree-two integrand is
\[
 \frac{-9x(s+y)p^2-9y(s+x)q^2-(2sU+18xy)z-sU P Q}{U^4}.
\]
The degree-zero scaled density is \(6/U^3\).
This yields zero coefficient of \(p^2-q^2\) on either symmetric domain.

For finite scale integrate \(s=1,\ 0\le x,y\le1\).
The moments of \(U^{-3}, x U^{-4}, xy U^{-4}\) are
\(1/6,7/216,(\log(4/3)-2/9)/6\), respectively.
For the direct UV cut, use \(t_i\in[\epsilon,L]\) and
\(\check K=K_\epsilon-K_0\) in the same sign of \(-\Delta\).
Integrate the difference \(s=1\) minus \(s=0\) on \(x,y\ge1\)
in the limit, always taking the difference before integration.
The needed moments are \(\int U_{s=1}^{-3}=1/6\),
\(\int xU_{s=1}^{-4}=2/27\), and
\(\int xy(U_{s=1}^{-4}-U_{s=0}^{-4})=(\log(2/3)-17/36)/6\).
For example \(U^{-4}=\int_0^\infty r^3 e^{-rU}dr/6\);
the last difference gives
\(\int_0^\infty (e^{-3r}-e^{-2r})(1+r)^2 dr/(6r)\).
Both tail differences used for the local jet are absolutely integrable.
The coefficient at degree zero follows by integrating \(6/U^3\)
in finite scale or its corresponding difference in direct UV.

The resulting table keeps the relevant power term separate. The
degree-two terms do not include a finite relevant subtraction.

| Prescription | Degree zero | \(\rho^2\) | \(p^2-q^2\) | \(p\cdot q\) | \(P Q\) |
|---|---:|---:|---:|---:|---:|
| Finite scale | \(1/L\) | \(1/24-(3/2)\log(4/3)\) | \(0\) | \(1/4\) | \(-1/6\) |
| Direct UV | \(-1/(2\epsilon)\) | \(1/24-(3/2)\log(2/3)\) | \(0\) | \(1\) | \(-1/6\) |

In particular the finite-scale minus direct-UV local degree-two jet
is \(-\tfrac32\log2\,\rho^2-\tfrac34 p\cdot q\). It is not a sum of
two cuts. The computation keeps generic source momentum and does not
use the exterior fermion equation. [Replay](replay-curvature-squared-heat-cut.js)
integrates the five jet coefficients in each prescription by an
independent deterministic quadrature.

## What this determines

This is the class-(a) term, not the full renormalized \(s_1 O_F\).
In the zero-exterior-vector projection the contact derivation
\(\{S_1^{(0)},O_F\}\) vanishes: each differential of \(O_F\)
with respect to \(V\) leaves at least one vector and \(O_F\) has
no antifields. This does not discard either incoming or outgoing
source transport. The finite-scale source commutator in the Stage 29
decomposition is not automatically the difference of the infinite
upper-time ordinary maps used in the [previous comparison](curvature-squared-outgoing-matter-source.md).
A match to the [bare direct BMHV primitive](curvature-squared-bulk-matter-defect.md)
requires auditing this transport and the relevant subtraction in
common coordinates, with the evanescent source included only once.
