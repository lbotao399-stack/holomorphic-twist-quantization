# Nonlinear descendant with two exterior vectors: a three-edge Majorana graph

Take pure semisimple \(\mathcal N=1\) SYM in the common standard gauge. For \(O=\Lambda^TC\Lambda/2\), consider the one-loop **ordinary** marked \(s_0O\) coefficient \(\xi g^3 V_\mu^b(p)V_\nu^c(s)\Lambda^d(q)\). Vector colors need not commute and polarizations are unprojected. Keep physical momenta generic in the infrared; the local UV polynomial at this degree has no derivatives. The insertion momentum is \(-p-s-q\), not constrained to vanish. This is a contribution to outgoing source transport, not a canonical heat cut or a complete nonlinear \(s_1O\).

## Census restricted to the cubic curvature descendant

The cubic marked vertex is \(g\,\bar\xi S^{MN}\Lambda^a (T^u)^{ae}V_M^uV_N^e\), \(S^{MN}=-i[\gamma^M,\gamma^N]/4\), with skew adjoint \(T^u\). A bridgeless one-loop graph on three exterior fields has either two ordinary cubic vertices, or one ordinary quartic. If the marked exterior line is the gaugino, the two loop endpoints at the source are vectors. Both ordinary vertices must supply an exterior vector; hence either two \(V^3\) vertices, or one \(V^4\) quartic. If the marked exterior line is one vector, the loop endpoints at the source are a vector and a gaugino. The remaining exterior slots are a vector and a gaugino. With two ordinary cubic vertices there are precisely two admissible families:
1. \(V^3\) carrying the other exterior vector and \(V\Lambda\Lambda\) carrying the exterior gaugino, with two vector loop edges.
2. Two \(V\Lambda\Lambda\) vertices, one carrying the other exterior vector and one carrying the exterior gaugino, with two fermion loop edges.

There is no quartic containing a gaugino slot in this pure physical action. Ghost or shifted auxiliary vertices cannot exhaust the two required physical endpoints and leave the designated exterior fields at this rigid degree. A marked self-loop is not one of these 1PI graphs. The bilinear linear-curvature and \(D\Lambda\) marked pieces have a separate higher-valence census and are not counted here.

## Family 2: exterior vector at the source and an ordered two-fermion path

Fix the source vector to be \(b,\mu\), and put \(B=\bar\gamma_\mu\), \(E=\bar\gamma_\nu\). The two placements of this source vector give the same contraction of the spin and color antisymmetries, for a factor 2. Follow the source gaugino to the ordinary vertex carrying exterior \(c,\nu\), then along the next gaugino edge to the ordinary vertex carrying the exterior \(\Lambda^d\). Its remaining vector slot returns to the source. The two ordinary vertices are distinguished by exterior fields, canceling the expansion \(1/2!\); each odd quadratic Majorana vertex supplies its full linearization, as in the [single-ordinary-vertex sign check](scalar-source-second-curvature-bubble.md). There is no closed spinor cycle or pair of identical parallel edges. After ordinary propagators are attached, each gaugino step carries \(+ig\not k\gamma_\rho T^a\), from the Wick vertex \(-gC_d\gamma_\rho T^a\) and oriented \(-i\not k C_d^{-1}\) propagator. In the zeroth UV jet both oriented gaugino momenta are \(k\); the return vector has the opposite orientation and the same squared momentum. Thus \(2g(i g)^2 S^{\mu n}= (ig^3/2)[B,\gamma_n]\) on the given open chain.

The ordered color factor is
\[
 \mathcal C_{bcd}
 =\sum_{a,e,j}(T^b)^{ae}(T^c)^{aj}(T^e)^{jd}
 =\operatorname{tr}_{\rm ad}(T^bT^cT^d).
\]
Indeed \((T^e)^{jd}=-(T^d)^{je}\) by full antisymmetry of the orthonormal structure constants and \((T^b)^T=-T^b\). This trace changes sign under \(b\leftrightarrow c\), by skew transposition followed by cyclicity. In particular, in \(\mathrm{SU}(2)\) with \((T^b)^{ae}=-\epsilon_{abe}\) it equals \(+1\) for \(b,c,d=1,2,3\), so the family need not vanish outside a Cartan slice.

In full-dimensional BMHV the angular average gives
\[
 \frac1{k^2}\left\langle\frac12\sum_n[B,\gamma_n]\not k E\not k\gamma_n\right\rangle
   =\frac{2-d}{d}\big[(3-d)BE-2\delta_{\mu\nu}I\big].
\]
First \(\langle\not k E\not k\rangle/k^2=(2-d)E/d\). Then use \(\sum_n\gamma_n E\gamma_n=(2-d)E\) and \(\sum_n\gamma_n BE\gamma_n=(d-4)BE+4\delta_{\mu\nu}I\). The second source assignment, with \(c,\nu\) at the source and \(b,\mu\) at the ordinary vertex, exchanges \(B,E\) and reverses the trace. Adding the assignments, with each exterior wave labeled once, leaves
\[
 i g^3\,\mathcal C_{bcd}\,
 U(d)\,\bar\xi[B,E]\Lambda^d,\qquad
 U(d)=\frac{(2-d)(3-d)}{d}.
\]
This multiplies the scalar radial integrand \(1/(k^2)^2\) of the local zeroth jet. Summation of integer-dimensional Clifford blades through \(d=8\) and direct \(\mathrm{SU}(2)\) color products check the angular and color identities.

## Pole, finite-scale heat jet, and finite regulator difference

There are **three original profiles** even though two fermion numerators removed one denominator from the angular jet. At fixed finite \(L\), minimal heat subtraction yields \((\log(L\mu^2)-\log8)/(4\pi)^2\) as in the [three-edge source integral](scalar-source-finite-scale-ordinary.md). Thus the heat jet has coefficient \(U(4)(\log(L\mu^2)-\log8)=(\log(L\mu^2)-\log8)/2\) after stripping \(i g^3\mathcal C_{bcd}\bar\xi[B,E]\Lambda^d/(4\pi)^2\).

In the \(L=\infty\) comparison, take generic fixed momenta before matching. In the difference one may put a common infrared mask on the UV Taylor term, because the subtracted higher jets have integrable ultraviolet decay and agree in both unregulated limits. With this mask the un-differentiated heat profile \(e^{-3\varepsilon k^2}\) shifts the scalar radial constant by \(-H\) relative to uniform four-dimensional \(\overline{\mathrm{MS}}\), \(H=\gamma_E+1+\log3\). At zero Taylor degree there are no derivatives of the profiles. In \(d=4-2\eta\), \(U(d)=\frac12-\frac54\eta+O(\eta^2)\). The BMHV pole residue is therefore \(1/2\), and the evanescent spin factor contributes \(-5/4\) to the DR finite part. The finite heat-minus-full-BMHV matching entry is
\[
 \boxed{\ \frac54-\frac{H}{2}\ }
\]
in the same stripped units. The remaining three cubic-source families, the bilinear marked source families, the incoming transport and the Ward cuts/restoring terms are not included. In particular this finite ordinary coefficient must carry the sign of the outgoing source map, not be added as a new cut.
