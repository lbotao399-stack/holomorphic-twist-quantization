# Complete pure-SYM Cartan quartic gauge/ghost/gaugino matching

This fills a restricted but complete bulk matching channel of the original physical theory: the 1PI sector, at external auxiliary, ghost and antifield values zero, with four external vectors polarized along one physical direction and colored along a fixed Cartan generator \(T\), with no external antifields or rigid ghosts. It uses the ordinary Lorenz–Feynman gauge with \(\partial\cdot V\), not background gauge. Determine only the local momentum-independent regulator difference. Subtracted off-shell graphs may have nontrivial nonlocal momentum dependence. Neither a full four-vector tensor at arbitrary color nor a physical supersymmetry Ward identity is inferred.

## 1. Recover the relevant topologies from the physical Hessians

Use real Euclidean gauge-field conventions and the pure-SYM BMHV action pinned at e1c7e80a07d7620ff426bcb99c7ec892fd3d6e14. At zero rigid ghosts and no external fermions, the one-loop no-source effective action is the Gaussian superdeterminant of the quadratic fluctuations. The quadratic auxiliary/nonminimal pair can be integrated on the Lorenz–Feynman slice; they have no interacting pure-vector Hessian determinant. In the canonical unshifted standard Costello gauge, the unphysical \(c,V^\ddagger\) propagator paired with the ordinary \(V^\ddagger[V,c]\) vertex is precisely the Faddeev–Popov ghost coupling on this slice. The canonical standard gauge at zero rigid ghosts gives the same vector coefficient as the Lorenz–Feynman slice here but is not identified with it in sources or other sectors. Its mixed ghost–auxiliary-antifield edge has no vector-dependent Hessian vertex at zero auxiliary background. The physical vector and gaugino propagators are the free Feynman and Dirac ones as in the pinned standard-gauge table. Our ghost count includes this coupling once, not a second separate antifield loop.

For the local comparison put the external fields at constant flat \(\bar V_\mu=v_\mu T\) **in the homogeneous ultraviolet numerator only**. This is legal after separating the homogeneous degree \(-4\) UV asymptote at generic nonexceptional external momenta; it is not a zero-momentum massless 1PI amplitude. On a charged adjoint color line write \(a_\mu\) for the real shift produced by \(g v_\mu T\) after Fourier transformation (it has fourth moment \(g^4(v^2)^2\) times the corresponding eigenvalue of \(T^4\)). With \(Q=k+a\), the gauge-field quadratic Hessian and ghost operator are
\[
 \mathcal M_{\mu\nu}=Q^2\delta_{\mu\nu}-Q_\mu Q_\nu+k_\mu k_\nu,
 \qquad \mathcal M_{\rm FP}=k\cdot Q.
\]
The second variation of \(F^2/4\) gives the covariant two-derivative term because the constant Cartan field is flat. The ordinary gauge-fixing term supplies \(k_\mu k_\nu\), **not** \(Q_\mu Q_\nu\). The gaugino operator is \(i\not Q\). This quadratic calculation counts all quartic one-loop topologies on this external slice: two quartic vertices, two cubic and one quartic vertex, four cubic vertices, the ghost box and the gaugino box. A tree joining a further cubic vertex with two Cartan external vector legs or coupling three Cartan fields to one other field vanishes because the corresponding commutators vanish. The discarded tree attachments are not neglected 1PI graphs.

## 2. DR–BMHV UV contact

On the span of \(k,Q\), the determinant of \(\mathcal M\) is \((k\cdot Q)^2\), as follows by resolving \(k\) into its components along and perpendicular to \(Q\). The other \(d-2\) directions have eigenvalue \(Q^2\). Thus the perturbative sum
\[
 \tfrac12\log\det\mathcal M-\log\mathcal M_{\rm FP}
 -\tfrac12\log\det_{\rm spin}(i\not Q)
 = \tfrac{d-4}{2}\log Q^2
\]
is an equality of the background-dependent integrands expanded near \(a=0\). Trace the full complexified adjoint eigenvalue list, including both members of each charged pair; the real bosonic trace-log has its own factor 1/2. The Majorana factor is \(1/2\) and the spin trace of the identity is 4. At quartic order set \(u=k\cdot a/(|k||a|)\). The coefficient in the logarithm is \(-1/2+4u^2-4u^4\), with angular mean \(-1/2+4/d-12/[d(d+2)]\). The latter vanishes at \(d=4\); the extra factor \(d-4\) makes the angular distortion \(O((d-4)^2)\) even before the simple radial UV pole. Consequently the **sum** has no finite regulator-specific DR contact relative to the common four-dimensional remainder. Individual sector evanescent contacts are generally nonzero; the isolated gaugino term in the companion note must not be used as the total.

## 3. Costello proper-time cutoff, graph by graph

Take \(L=\infty\) after fixing nonexceptional momenta. At leading UV order each internal edge carries \(h=e^{-\varepsilon k^2}\). Put \(t=|a|/|k|\), \(e=a/|a|\), \(n=k/|k|\), and
\[
 X=2uI-ne^t-en^t,\qquad Y=I-ee^t .
\]
The vector determinant now expands as \(\tfrac12\operatorname{tr}\log[I+h(tX+t^2Y)]\), since cutoff factors belong to internal edges, not to external Hessian increments. Its order-four coefficients, in the order two-quartic, two-cubic/one-quartic, four-cubic, are
\[
 -\tfrac14h^2\operatorname{tr}Y^2,\qquad
 \tfrac12h^3\operatorname{tr}X^2Y,\qquad
 -\tfrac18 h^4\operatorname{tr}X^4 .
\]
The factor three for the position of the single \(Y\) is canceled by the third-logarithm coefficient. In the \((e,n_\perp)\) plane \(X\) has eigenvalues \(u\pm1\) and \(Y\) is \(\operatorname{diag}(0,1)\); the orthogonal complement has \(X=2uI,Y=I\). Hence
\[
 \operatorname{tr}Y^2=3,\quad
 \operatorname{tr}X^2Y=1+11u^2,\quad
 \operatorname{tr}X^4=2+12u^2+34u^4 .
\]
For the ghost, \(-\log(1+htu)\) gives \(+\tfrac14 h^4 u^4\). The Majorana vector box gives \(+\tfrac12h^4(8u^4-8u^2+1)\) from its complete spin trace and loop factor. With four-dimensional angular moments \(\langle u^2\rangle=1/4,\ \langle u^4\rangle=1/8\), the five coefficients are
\[
\begin{array}{c|rrr}
 & h^2&h^3&h^4\\\hline
 \text{gauge}&-3/4&15/8&-37/32\\
 \text{ghost}&0&0&1/32\\
 \text{Majorana}&0&0&0
\end{array}
\]
and their undamped scalar sum is zero. Thus the pure physical vector sector here has zero combined UV log residue, but the different edge counts prevent the finite cutoff integrals from canceling. With radial variable \(w=\varepsilon k^2\) the surviving difference is exactly
\[
 \int_0^\infty \frac{dw}{w}\left[-\tfrac34e^{-2w}+\tfrac{15}{8}e^{-3w}
                                      -\tfrac98e^{-4w}\right]
   =3\log2-\tfrac{15}{8}\log3 .
\]
Use \(\int dw(e^{-aw}-e^{-bw})/w=\log(b/a)\). The heat-minus-DR local raw bulk term on this slice in the physical action convention is therefore
\[
 \Delta S^{\rm raw}_{1,\rm Cartan}
  =\frac{g^4\operatorname{tr}_{\rm ad} T^4}{(4\pi)^2}
     \left(3\log2-\tfrac{15}{8}\log3\right)
       \int d^4x\,(v_\mu v_\mu)^2 .
\]
The coefficient is nonzero: \(2^{24}>3^{15}\). The vanishing log in this Cartan restriction is consistent with nonzero coupling renormalization: the gauge-invariant (F^2) density has no four-vector term on this slice. All terms are obtained from ordinary vector-momentum amplitudes; the constant Cartan restriction is a diagnostic for their local part. Momentum-dependent ultraviolet subtractions vanish here because the four-vector channel has degree zero. One rigorous comparison is to subtract, outside a common large rotationally invariant momentum ball, each homogeneous leading integrand with its corresponding regulator factors. The difference of the resulting remainders tends to zero by the additional power of decay (the finite-momentum heat factors differ from the homogeneous ones by a factor tending to zero after radial rescaling). The leading terms are exactly those above. At nonexceptional momenta the bounded region is IR integrable. No shift of a divergent four-dimensional integral is used.

For example, write its coefficient as \(\kappa_T\) and choose \(\{S,V^{\ddagger\mu}\}=\delta S/\delta V_\mu\). The linear vector-antifield row contains \(4\kappa_T v_\mu(v_\nu v_\nu)\), with the opposite sign for the corresponding finite heat-scheme matching term if gauge and physical coordinates are held fixed. The classical gauge variation is \(-4\kappa_T\int v_\mu(v^2)\partial_\mu c^T\). In a projection to the single Cartan direction, the classical supersymmetry variation of this local functional also gives \(-4i\kappa_T\int (v^2)v_\mu\,\bar\xi\gamma_\mu\Lambda^T\). This last expression is the induced variation of a known local action term, not the microscopic sum of \(\xi\)-linear cut graphs.

This supplies the raw isolated Cartan quartic part of the bulk finite matching and, by differentiation, its local \(V^\ddagger\to V^3\) Hamiltonian contribution. A gauge-restored comparison must combine it with the other \(\xi^0/\xi^1\) Ward rows and the composite map. The formula does not determine the conserved \(Q_1\) or all of \(s_1\).

Run `node replay-cartan-quartic.js` for the exact trace, determinant and edge-count checks. Independent review also checked the conventional FP loop from the pinned canonical unshifted propagator, the auxiliary exclusion, DR normalization, and the vanishing of the combined DR contact.
