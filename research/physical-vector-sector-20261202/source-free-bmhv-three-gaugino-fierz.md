# The physical three-gaugino BMHV Fierz triangle has zero local projection

Work with the positive insertion \(\Delta_\xi=\frac12\{S_d,S_d\}|_{\xi^1}\), pure semisimple SYM and the chiral standard gauge, with the same conventions as the [source-free vector rows](source-free-bmhv-fierz-vector-rows.md). The exterior waves are three **physical** gauginos and one commuting rigid spinor; there is no composite operator insertion. The auxiliary \(D\), multiplier \(B'\), and the antifield complex are retained, although they are not external in this projection.

## 1. The primitive triangle and its ordered numerator

At one loop a bridgeless primitive has exactly two internal slots per vertex. The bare defect is cubic in gauginos, so it supplies one exterior gaugino. To supply the other two, there are exactly two additional cubic vertices (the alternative pure quartic has no gaugino endpoints). Each ordinary vertex must have both one interior and one exterior gaugino. The two possible actions with gaugino slots are the ordinary \(V\Lambda\Lambda\) vertex and \(\Lambda^\ddagger c\Lambda\). The latter has only one physical gaugino slot and cannot supply both endpoints. Thus the two \(V\Lambda\Lambda\)'s share a \(VV\) covariance, and each joins the defect by a gaugino covariance. No \(D\) or ghost–antifield covariance can replace the vector edge between these ordinary vertices. This incidence test is for a primitive triangle, not for tree appendages.

Fix the defect exterior label \(a\) and put exterior packets \(b,c\) at \(z_b,z_c\), with the defect at \(z_0\). Each packet includes an independent odd spinor wave, a color, and a momentum. Keep the waves generic with \(p_a+p_b+p_c=0\). One routing has phases \(e^{ik(z_0-z_b)}\), \(e^{i(p_b+p_c-k)(z_0-z_c)}\), \(e^{i(k-p_b)(z_b-z_c)}\) on the two rooted fermions and the vector, respectively. The phases of the external waves then cancel at each vertex. At finite \(d\) the two ordered rooted numerators are \(+ig\not k\,\gamma_M T^m\) and \(+ig(\not p_b+\not p_c-\not k)\gamma^M T^m\). This follows from the ordinary signed Majorana cross vertex \(-gC_d\gamma_M T^m\) and the covariance \(-i\not k C_d^{-1}/k^2\).

Let \(K_{ijk}\) be the three-term symmetric spin tensor at the defect as in the [explicit defect Hessian](xi-one-bulk-fierz.md), including the contracted \(\bar\xi\) but excluding the pure color-phase factor \(-ig f_{a uv}\). The ordered cubic coefficient with the exterior spin factors \(b,c,a\) reads
\[
 -ig f_{a uv}\,K_{ijk}
  (ig\not k\gamma_M T^m)_{u i,\,b r}
  (ig(\not p_b+\not p_c-\not k)\gamma^M T^m)_{v j,\,c s}
  \Lambda^b_r\Lambda^c_s\Lambda^a_k ,
\]
times the three scalar covariances. In this notation \(f_{a uv}\) is purely color and the spin-color matrix notation on each rooted factor includes its indicated indices. In the defect's skew quadratic Hessian the two rooted branches give the cross term with no \(1/2\): both branch assignments agree by exchanging two odd waves and the skew Hessian indices. The ordinary cross vertices are their full skew linearizations, as there is a distinguished exterior slot at each. The order \(b,c,a\) is an even cyclic permutation of \(a,b,c\). There is no extra closed-fermion trace sign; the loop closes through a vector.

For the logged UV Taylor jet only, set \(A=\not k,\ u_0=k^2\) and write the two slashes as \(A,-A\). The two vertex phases now give the common \(+g^2\) before the factor \(-ig\) from the defect. The angular ordered spin kernel at this jet, before external projection and the choice of which gaugino is at the defect, is proportional to
\[
 \frac{u_0}{d}\sum_{M,N} K_{ijk}
      (\gamma_N\gamma_M)_{ir}(\gamma_N\gamma^M)_{js}.
\]
Keep the external momenta when defining the triangle. A Taylor subtraction on the ultraviolet region gives the zero-degree local logarithmic coefficient above; the subtracted remainder has better UV degree and a vanishing strictly four-dimensional bare Fierz vertex. All denominators at generic momenta are IR integrable, and the primitive has no subdivergence. This avoids setting the massless integral to zero as scaleless. It also shows that any evanescent-times-pole effect, if present, has no exterior derivatives.

## 2. Color and exterior-slot sum kill the angular coefficient

For the fixed assignment the color contraction is
\[
 \sum_{u,v,m} f_{a uv}(T^m)^{u b}(T^m)^{v c}
   = \operatorname{tr}_{\rm ad}(T^aT^bT^c)
   = \tfrac12 C_A f_{abc}.
\]
To derive it, replace \((T^m)^{u b}=-(T^b)^{u m}\) and similarly on the other factor. The sum over \(m\) becomes \(-(T^b T^c)^{uv}\) by skewness, and \(f_{auv}=(T^a)^{uv}\). This shows directly that no symmetric color tensor enters. It remains true after each choice of defect exterior label and for every simple factor. Independent external odd packets imply that the full coefficient is antisymmetric under exchange of the combined color–spin labels. Factoring the common antisymmetric \(f_{abc}\), it is therefore **symmetric** under all permutations of the three spin indices. This is the spin projection to apply to the angular kernel, not a separate cyclic sum in a distinguishable-spinor theory.

The projected angular tensor is invariant under physical \(\operatorname{Spin}(4)\), with the rigid spinor retained as a spurion. Denote the two Weyl modules by \(S_+,S_-\). The exterior spin representation is
\[
 \operatorname{Sym}^3(S_+\oplus S_-)
 = (3/2,0)\oplus(1,1/2)\oplus(1/2,1)\oplus(0,3/2).
\]
Here \((j_L,j_R)\) are spins for the two \(\mathrm{SU}(2)\) factors. None pairs to a scalar with a single rigid Weyl spinor. In explicit two-spinor contractions: with a positive-chirality rigid spinor, the only possible chirality distributions of the three exterior spinors are three positive, or one positive and two negative. In the first, every invariant pairs at least one set of two exterior positive spinors via an antisymmetric epsilon; in the second the two negative slots must be paired by an epsilon. Both vanish under the required exterior spin symmetrization. The negative-chirality test works with the factors exchanged. Consequently the angular kernel's complete physical exterior sum vanishes already as a local tensor; no evanescent pole survives. The unexpanded ordered, unprojected graphs are not claimed to vanish individually. This uses neither the gaugino equation of motion nor a light-cone restriction.

The [replay](replay-source-free-three-gaugino.js) checks the sign of the ordered SU(2) color tensor and the symmetric spin character. The result proves the zero \(\xi\Lambda^3\) projection and closes this local, field-only primitive one-rigid-ghost Fierz sector for pure SYM: the one-gaugino cycles emit only vectors and give the previously computed \(V\Lambda,V^2\Lambda,V^3\Lambda\); the one-vertex color tadpole has \(f_{auu}=0\); any further exterior physical slot would make these primitive evanescent insertions superficially UV convergent. The corresponding gauge-kinetic restoring representative is the one in the [sign audit](source-free-bmhv-ward-sign-audit.md). This scope leaves higher rigid-ghost degree, the antifield/nonminimal algebra, finite scheme normalization and generic matter open.
