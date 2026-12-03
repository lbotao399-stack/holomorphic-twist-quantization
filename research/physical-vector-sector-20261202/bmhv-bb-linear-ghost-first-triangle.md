# Linear rigid degree: the field cubic and the first ghost–antifield triangle

The source and action are the same as in the
[quadratic-ghost closure](bmhv-bb-quadratic-ghost-closure.md),
with \(d=4-2\epsilon\), Fourier convention \(\partial\mapsto+ip\),
and normalized \(O_b(t)=\kappa^{AB}\widehat f_A(t)\widehat f_B(t)/16\).
Write \(\theta=\lambda^{\ddagger-}\), \(\xi=t\xi_0\),
and \(K=g^2 C_{\rm adj}/(4\pi)^2\). The ordinary ghost \(c\)
is not the rigid SUSY ghost.

## Three exterior gauginos at \(g^3t\)

The [Cartan census](bmhv-bb-local-channel-census.md) requires three
exterior \(\lambda_+\)'s. A linear mark with an interior
fermion and vector has one cycle with three ordinary gauge–gaugino
currents, each with an exterior \(\lambda_+\). On the immediate
marked fermion edge the hat word is \(\Gamma(\hat k)\) if the
current's vector is barred, and
\(\Gamma(\hat k)^2\Gamma^m\) if it is hatted; the slash type
is forced by equal physical chiralities. Both words project
to zero. Nonlinear marks have too many internal ends unless the
marked gaugino is exterior, in which case the hat derivative
or rank-one hat matrix kills the vertex.

A cubic bulk Fierz terminal in the primitive cycle must emit
one exterior \(\lambda_+\). The other two are emitted by
ordinary currents whose vector ends attach to the two barred
curvatures of the unvaried source. If the bulk exterior gaugino
is in the ghost bilinear that bilinear is zero. If it is in the
ordinary current factor, either a barred or hatted contracted
bulk index leaves one hat matrix on each path to a barred
ordinary current. This is the same one-edge calculation as
in the [two-gaugino auxiliary row](bmhv-bb-dagger-lambda-plus.md),
with a barred current in place of its rigid auxiliary vertex.
The entire primitive cubic row is thus zero before integration.

## Exterior \(\theta(p)\) and \(c(q)\) at \(g^2t\)

Let \(\rho=p+q\), and let \(f^{(1)}(r)=iL_\mu(r)V^\mu(r)\).
The ordinary BRST terminal \(B=g C c\lambda\theta\) must have
its ghost internal: with both \(c\) and \(\theta\) exterior
it would have just one internal end. The exterior \(c(q)\)
comes from the Faddeev–Popov terminal \(F=+g C(\partial c')Vc\).
In particular the \(F\) sign is the ordered action sign after
moving the odd \(c'\) to the front. The marked triangle is
\[
\begin{array}{c|l}
 M & \lambda_A(k), V^A_\mu(\rho-k)\\
 B & c_B(k-p),\lambda_A(-k),\theta_D(p)\\
 F & c'_B(p-k),V^A_\mu(k-\rho),c_F(q).
\end{array}
\]
The marked curvature has numerator \(2 e_+\Gamma(\hat k)\).
At this valence the mark must be linear: no exterior vector
or gaugino is available. \(\Delta_0^{(1)}\) cannot participate
because it has three fermion ends, none of which is exterior.
The degree-zero source term has no marked variation, and taking
an unvaried source antifield as exterior cannot supply the
required rigid degree for this cycle.

With slot order \(M,B,F\), the internal fermion contraction
crosses the internal \(c\), giving one minus, and the ordered
\(cc'\) contraction gives no further minus. There are two
negative action-expansion signs. The color symbols are
\(C_{DBA}C_{BAF}=C_{\rm adj}\delta_{DF}\).
Projection onto the external left antifield selects the
hatted slash of the propagator. With
\(\chi_0=\gamma_5|_{\text{left}}\), the same charge-conjugation
identity as in the [two-leg mixing calculation](bmhv-bb-xi2-mixing.md)
gives \(\chi_0 e_+ C_d^{-1}\Theta=-\theta\). The two source
phases and the propagator yield \(2i(-i)=2\). Thus the numerator
for a single mark, including the Wick sign, the \(F\) factor
\(i(p-k)_\mu\), and the spin projection, is
\[
 +2i g^2 C_{\rm adj}\,\theta_D(p)c_D(q)\,
       \hat k^2 L(\rho-k)\cdot(p-k).
\]
Here both barred and hatted propagators have been used before
projection, rather than extending the exterior ghost momentum
out of four dimensions.

Transversality gives \(L(\rho-k)\cdot(p-k)=-L(\rho-k)\cdot q\).
Divide by \(k^2(k-p)^2(k-\rho)^2\) and shift
\(k=u+x_1p+x_2\rho\) on the ordinary Feynman simplex.
The normalized mean of \(\rho-\bar k\) is \((p+2q)/3\).
The loop radial integral gives
\[
 \int\frac{d^d u}{(2\pi)^d}\frac{\hat u^2}{(u^2+\Delta)^3}
 = \frac{d-4}{4}\frac{\Gamma(\epsilon)}{(4\pi)^{d/2}}
   \Delta^{-\epsilon}
 \longrightarrow -\frac1{2(4\pi)^2}
\]
with \(\Delta=x_0x_1p^2+x_0x_2\rho^2+x_1x_2q^2\).
Since \(L(q)\cdot q=0\), the two markings and the factor \(1/16\)
give the signed primitive amplitude
\[
 [t]\,\mathcal A_{\theta c}(p,q)
   = +\frac{iK}{24}\theta_D(p)c_D(q)L(p)\cdot q.
\]
In particular the zero-transfer check is zero but the generic
local-transfer amplitude is not. The polynomial is displayed in
the same linear-curvature \(L\) convention as the previous
diagram tables, without integrating a total derivative away.
The three- and four-leg ghost–antifield terms and finite source
transport are not fixed by this calculation.
