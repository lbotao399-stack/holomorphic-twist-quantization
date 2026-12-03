# Open colors and holomorphic covariant derivatives: the BMHV two-field calculation

Use the [pinned action and conventions](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/3dbdd6e35494fb3d5fc5061ffeca2ffb8d4c8f4a/article_current/sec3_dr_oneloop.tex)
and the same fixed chiral supercharge and \(\widehat f_A\)
as in the [contracted result](bmhv-bb-full-renormalized.md).
This computes **primitive \(g^2\), one rigid ghost, and exterior
\(V^D(p),\bar\lambda^F(q)\)** for
\((\nabla_u^m\widehat f)_A(\nabla_v^n\widehat f)_B\)
with both source colors open. Here \(u,v\) pick holomorphic
directional derivatives \(\nabla_{+\dot a}\). Polarizing the
powers gives arbitrary totally symmetric dotted indices at
each site. Multiply the result by \(1/16\) to use the \(b_A,b_B\)
normalization. The formula does not set the exterior gaugino
equation of motion to zero. This is not the full renormalized
open-color descendant: its ordinary BRST image is nonzero,
and the corresponding source and output subtractions have to
be matched separately.

## Exact integrands with a specified marked site

Mark the \(A\) site. Write \(\rho=p+q\), and route the marked
fermion with momentum \(k\) and the unvaried vector with
\(r=\rho-k\). Define \(f_{++}^{(1)}(s)=iL_\mu(s)V^\mu\),
\(E(s)=i s_{+\dot a}\bar\lambda^{\dot a}(q)\) using the
Fourier derivative convention, and the symmetric normalized
simplex measure \(2\,dx_1\,dx_2\) on
\(x_0+x_1+x_2=1\).
For a holomorphic direction let \(is_u\) denote the symbol of
\(\partial_u\) on momentum \(s\); this notation does not
introduce an additional Fourier phase into \(E\).

The two-current triangle has open color
\(C_{ADI}C_{IBF}\) and propagator squares
\(k^2,(k-p)^2,(k-\rho)^2\).
Its spin numerator before the radial integral is
\[
 -2ig^2 C_{ADI}C_{IBF}\hat k^2 e_+
 (2V\cdot k-\bar{\not V}\bar{\not p})\bar{\not L}(r).
\]
The \(\bar{\not L}\) term on its own vanishes because
\(e_+\bar{\not L}(r)=0\); the other term uses the
two-component Schouten identity. With the radial factor
\(-1/[2(4\pi)^2]\), the resulting open amplitude is
\[
 \frac{2ig^2 C_{ADI}C_{IBF}}{(4\pi)^2}
 \Big\langle (ia_u)^m(ib_v)^n (L(p)\!\cdot V)E(b)\Big\rangle,\qquad
 a=x_1p+x_2\rho,\quad b=\rho-a.
\]
Here \(\langle\cdot\rangle\) is only the simplex average;
\(a,b\) in this formula are insertion momenta *after* the
radial integration, not raw loop momenta.

The triangle with one ordinary cubic gauge vertex and one
gauge–gaugino current has open color \(C_{BID}C_{AIF}\).
Its loop denominators are \(k^2,(k-q)^2,(k-\rho)^2\).
The numerator after summing the barred and hat vector paths is
\[
 2ig^2 C_{BID}C_{AIF}\hat k^2 e_+
 \left[-(L(r)\cdot V)(2\bar{\not p}+\bar{\not q})
          +2(p\cdot L(r))\bar{\not V}\right].
\]
Using Schouten, the radial integral gives
\[
 \frac{ig^2 C_{BID}C_{AIF}}{(4\pi)^2}
 \Big\langle (ia_u)^m(ib_v)^n
 \left[(L(b)\!\cdot V)E(q)+2(L(p)\!\cdot V)E(b)\right]\Big\rangle,
 \qquad a=x_1q+x_2\rho,\quad b=\rho-a.
\]
The signs and common normalization against the curvature and
fermion rules are those of the
[independent two-leg calculation](bmhv-bb-xi2-curvature-terminal.md);
the distinct color paths above follow from placing the marked
fermion at \(A\) and the unvaried curvature at \(B\).

For either triangle the derivative factors before shifting are
\((ik_u)^m(ir_v)^n\). The shifted loop components in these
factors and in the remaining \(L,E\) tensors are all holomorphic
covectors in the same totally isotropic plane. Every term
with residual shifted loop components is either odd or contains
a metric pairing of two such covectors, hence vanishes in the
radial integral. This makes the displayed averages valid at
every symmetric derivative order in the two-field channel;
no zero-transfer choice is required.

The one-site hat-vector bubble with exterior curvature at \(B\)
has the separate amplitude
\[
  -\frac{2ig^2 C_{\rm adj}}{(4\pi)^2}\,
       \delta_{AF}\delta_{BD}(iq_u)^m(ip_v)^n
       (L(p)\cdot V)E(q).
\]
Both internal lines at the marked site have total momentum \(q\);
the derivative acts on that total, not on a freely chosen line
momentum. The two triangles and the bubble with the \(B\) site
marked are obtained by exchanging \(A,u,m\) with \(B,v,n\).
The two open contractions are to be kept separate, including
when their unweighted sums happen to coincide.

At this order the remaining source insertions come from
linearizing one of the connection pieces in the covariant
derivatives or from the nonlinear unvaried curvature.
In the first case, if the added gauge field is exterior, the
internal barred vector comes from a linear curvature; if that
curvature is exterior, the internal vector comes from the
holomorphic connection. In the latter case and for a two-vector
unvaried curvature, the internal vector is again in the
holomorphic polarization. In each case the spin chain is
proportional to \(e_+\bar{\not L}(r)=0\), or to
\(e_+\bar{\not u}=0\) (and likewise for \(v\)); acting with more
holomorphic derivatives changes only momentum scalars. These
connection bubbles are zero before integration, not suppressed
by putting \(p\) or \(q\) on shell. A bulk cubic Fierz defect
would have to emit the only exterior gaugino and would then
leave no way to turn both vector ends of the unmarked source
into fermion lines in a primitive cycle.

## First descendant check

For one derivative, the matrix of coefficients of
\((p_u,q_u)\otimes(p,q)\) in the first marked-site moment
\(\langle a_u b\rangle\), and of the same basis in the
unvaried-site moment \(\langle b_u b\rangle\), is
\[
\begin{array}{c|cc}
 & \langle a_u b\rangle & \langle b_u b\rangle\\ \hline
\text{two currents}&
\left(\begin{smallmatrix}1/6&5/12\\1/12&1/6\end{smallmatrix}\right)&
\left(\begin{smallmatrix}1/6&1/4\\1/4&1/2\end{smallmatrix}\right)\\
\text{cubic gauge vertex}&
\left(\begin{smallmatrix}1/6&1/12\\5/12&1/6\end{smallmatrix}\right)&
\left(\begin{smallmatrix}1/2&1/4\\1/4&1/6\end{smallmatrix}\right)
\end{array}
\]
with the factor \(i\) of the additional derivative outside each
matrix. These are exact simplex moments, as checked in the
accompanying finite replay. At zero derivatives the two colors
combine after reflecting the marked site and recover the
previous off-shell open-color two-leg result. In particular an
individual diagram cannot be differentiated by treating its
zero-derivative amplitude as a single-site local insertion.
The next discriminating calculation is a three-field
\(g^3\) descendant with a physical vector on a derivative
connection; the two-field kernel alone does not fix its
color structures or the fully subtracted open result.


## Flat two-site kernel from the open-color sum

The class comparison can be done **without contracting the two
source colors**. For \(C_{ADI}C_{IBF}\), pair the two-current
triangle marked at \(A\) with the cubic-gauge triangle marked
at \(B\). The latter has the same color because
\(C_{AID}C_{BIF}=C_{ADI}C_{IBF}\).
Reflect the simplex corners \(x_0\leftrightarrow x_2\)
in the second graph. This exchanges its \(a,b\) relative to
the first graph, so the factors belonging to source sites
\(A,B\) now coincide. Their two spin kernels add pointwise:
\[
 2(L(p)\cdot V)E(b)
  +2(L(p)\cdot V)E(a)+(L(a)\cdot V)E(q)
 =2(L(p)\cdot V)E(p)+(L(a)\cdot V)E(q)
   +2(L(p)\cdot V)E(q).
\]
The other ordered color follows by exchanging source sites.
All remaining terms on the right, and the one-site bubbles, are
explicitly proportional to the linear gaugino equation symbol
\(E(q)\). Thus the two-field class projection has exactly a
flat simplex measure for each ordered color separately. At one
derivative on \(A\) the two ordered color factors multiply
\(i(2p_u+q_u)/3\) and \(i(p_u+2q_u)/3\), respectively,
in the class kernel. This checks the flat-weight prediction of
the pinned all-derivative theorem at \(g^2\), including the
reflection of the source sites. It does not identify
the displayed EOM remainder alone with the full BV variation
at open color: that requires the missing ghost and antifield
components and the covariant sourced Ward identity.
