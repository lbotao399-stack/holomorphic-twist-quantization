# Ordinary finite BMHV incoming form factor with one vector and one minus gaugino antifield

Keep the independently routed barred exterior momenta \(p\) on the
vector \(V\) and \(q\) on \(\lambda^{\ddagger-}\). Let \(r=p+q\), and
assume \(p^2,q^2,r^2>0\) in Euclidean signature. As in the
[ordinary source pole audit](bmhv-bb-antifield-incoming-poles.md), use
the source \(bb=\kappa(f_{++}+2it\lambda^{\ddagger-},
f_{++}+2it\lambda^{\ddagger-})/16\) and shifted Feynman gauge.
The form factors below are at order \(g^2\), in units
\(g^2 C_{\rm adj}/(4\pi)^2\), with the tree prefactor, pairing and
common Fourier phase stripped. They are not marked \(s_1(bb)\).

## The two bubbles

Write \(F(k,V)= (s_1\cdot k)(s_2\cdot V)
-(s_2\cdot k)(s_1\cdot V)\), where \(s_a\) are the Euclidean
Cartesian vectors projecting \(V\) to \(V_{+\dot a}\). Thus \(F\)
is the linear curvature with its Fourier factor of \(i\) removed.
Set \(B(P)=2-\log(P^2/\mu^2)\).
The two finite, ordinary \(\overline{\mathrm{MS}}\)-subtracted
bubbles are
\[
 -\frac32F(p,V)B(p),\qquad
 [-2F(p,V)+F(q,V)]B(q).
\]
Both numerators are affine in the loop momentum. The exact
\(d\)-dimensional first moment of a bubble with denominators
\(k^2,(k-P)^2\) is \(P_\mu/2\) times the scalar bubble,
by the change of variable \(k\mapsto P-k\). Thus the same tensor
coefficients multiply the pole and its finite scalar remainder.

## The triangle at general nonexceptional momenta

The source has two linear barred curvature factors. The rigid
bulk terminal is purely barred, as proved in the
[two-antifield audit](bmhv-bb-two-antifield-finite.md).
It follows from the connectivity that the ordinary cubic vertex
also has three barred indices: two internal barred vectors and
the exterior \(V\). No numerator trace over all \(d\) polarizations
occurs at this order.

Define \(X(k)=(s_1\cdot k)s_2-(s_2\cdot k)s_1\). Write \(d_a\)
for the Cartesian vectors projecting to \(V_{-\dot a}\), and
\(R_{\alpha\beta}=(d_1)_\alpha(d_2)_\beta-(d_2)_\alpha(d_1)_\beta\).
All dots are bilinear Euclidean contractions, without complex
conjugation. With ordered incoming ordinary-vertex momenta
\(a=k+q,\ b=-(k+r),\ c=p\), contract the standard cubic tensor
\[
 G_{\beta\nu\gamma}
 =\delta_{\beta\nu}(a-b)_\gamma
  +\delta_{\nu\gamma}(b-c)_\beta
  +\delta_{\gamma\beta}(c-a)_\nu.
\]
The stripped loop polynomial before the overall scalar
normalization is
\[
 N(k)=X_\alpha(-k)R_{\alpha\beta}G_{\beta\nu\gamma}
                  X_\nu(k+r)V_\gamma .
\]
This displays all momentum and vector dependences. The companion
replay contracts it without imposing the vector equation of motion.

Let \(x+y+z=1\) denote the weights for the lines of momenta
\(k,k+q,k+r\), respectively, and integrate over the simplex with
plain measure \(\mathrm dy\,\mathrm dz\). Set
\[
 h=yq+zr,\qquad \Delta=xyq^2+xzr^2+yzp^2,\qquad
 L(k)=\tfrac12\sum_{\mu=0}^3\partial_{k_\mu}^2 N(k).
\]
Here \(L(-h)\) is the trace of the shifted rank-two coefficient.
After shifting \(k=\ell-h\), the rank-zero part is \(N(-h)\);
odd ranks integrate to zero. The stripped triangle finite form
factor is the explicit integral
\[
 \boxed{\displaystyle \int_{\rm simplex}\!
 \left[-\frac{N(-h)}{2\Delta}
       +\frac{L(-h)}4\log(\Delta/\mu^2)\right]\,\mathrm dy\,\mathrm dz .}
\]
The normalization \(-1/2\) multiplying the polynomial \(N\)
is fixed here by the independently computed barred triangle
pole. Explicitly the residue before that normalization is
\(\int L(-h)/2=F(p,V)+2F(q,V)\). It is verified on all
32 Cartesian vector/momentum basis coefficients, separately
for \(p\) and \(q\). The calibrated residue is therefore
\(-F(p,V)/2-F(q,V)\), and the coefficient of \(F(q,V)\)
cancels only in the **sum of poles**, not in the separate finite
form factors.

For the rank-two integral the Gaussian pair on the Schwinger
radial integral is \(\bar g_{\mu\nu}/(2T)\), so its UV factor is
exactly \(\Gamma(\epsilon)/2\) times the barred trace. There is no
leftover angular factor of \(1/d\) once the radial integral is
combined with the numerator. The rank-zero integral involves
\(\Gamma(1+\epsilon)\) and has no UV pole. In this ordinary row the
finite terms come from scalar integration, not from any explicit
evanescent numerator multiplying a pole. This statement does not
extend to the marked Ward insertion or to graphs at higher powers
of \(g\).

Run the companion JavaScript with Node to replay the 32 exact
basis-coefficient checks and two numerical simplex refinements.
The numerical data are controls on the integral representation,
not certified interval enclosures.
