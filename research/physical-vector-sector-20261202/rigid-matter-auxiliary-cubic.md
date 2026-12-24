# Physical auxiliary–scalar and gauge-Yukawa cubic vertices in the rigid Ward row

Compute the primitive ordinary one-loop coefficients of \(D\bar\phi\phi\) and \(\bar\phi\Lambda\Psi\) at order \(\hbar g^3\) in the physical standard gauge of massless Abelian \(\mathcal N=1\) matter with \(W=0\). Here \(\Psi,\Lambda\) are the Majorana matter fermion and gaugino, and \(a=ge_i\) denotes the coupling to the selected flavor in an anomaly-free collection. These vertices are the two ordinary cubic terms for the local one-ghost \(\xi D\bar\phi\psi\) Ward projection. No field is integrated out: the auxiliary \(D\), multiplier \(B'\), and \(F,\bar F\) are retained. The BMHV scalar derivative and gauge-auxiliary Gaussian are full \(d\)-dimensional; the physical sterile matter current is barred. In the heat calculation use the same factor \(h_{\varepsilon,L}\) on each original proper-time edge even when a numerator cancels a denominator. All external momenta are physical, nonexceptional Euclidean momenta. Vertex signs are those of the action, with the negative logarithm after Wick expansion.

## 1. External \(D,\bar\phi,\phi\)

External \(D(q)\) must be at the ordinary \(-a D\bar\phi\phi\) vertex. If that vertex also supplies an exterior scalar, only one internal slot remains, which is a bridge. Thus the exterior \(D\) splits a scalar line in the ordinary scalar self-energy. This allows four diagrams, a vector spectator joining two scalar currents, an auxiliary spectator joining two auxiliary currents, and the two mixed spectator orientations. It does not allow the fermion–gaugino self-energy bubble, which has no internal scalar, or the seagull tadpole, which has only an internal vector. A two-vertex graph using a \(VV\bar\phi\phi\) seagull would have to join its two internal vectors to scalar ends at the \(D\) vertex. Neither the multiplier nor the matter auxiliary has an ordinary vertex for this census.

Let \(\bar\phi(p),\phi(-p-q)\) be the two exterior scalars. Route the scalar into the \(\bar\phi\) terminal with momentum \(k\), and the spectator into that terminal with \(-\ell\), \(\ell=k+p\). The scalar end at the \(\phi\) terminal has momentum \(q-k\); the spectator enters with \(+\ell\). Define \(v=k-p\), \(w=k-p-2q\). The two ordinary scalar-vector currents are \(+av_\mu,+aw_\mu\); the ordinary auxiliary vertices are both \(-a\). The exterior \(D\) split contributes \(+a\), because it differentiates the scalar inverse via \(-G(-a)G\). After stripping \(a^3\), including the crossed effective-action sign and the \(DD=-1\) contact, the remaining four numerators with common denominator \(k^2(k-q)^2\ell^2\) are
\[
 \begin{array}{c|r}
  VV &-v\cdot w\\
  \text{vector at }\bar\phi,\ D\text{ at }\phi &-v\cdot\ell\\
  D\text{ at }\bar\phi,\ \text{vector at }\phi &+w\cdot\ell\\
  DD &+\ell^2
 \end{array}
\]
The opposing mixed signs follow from \(\langle V(-\ell)D(\ell)\rangle=-\ell/\ell^2\) and \(\langle V(\ell)D(-\ell)\rangle=+\ell/\ell^2\), with the profiles restored on the spectator in heat. Thus the **exact** numerator is
\[
 (w+\ell)\cdot(\ell-v)=4p\cdot(k-q).
\]
The unsummed individual zeroth UV jets would be logarithmic. The sum is integrable at large momentum, and has only the three separated, integrable ordinary propagator singularities at generic momenta. There is no hat numerator left: the full-dimensional scalar and mixed-gauge contractions combine to leave a physical \(p\) on one end. The common finite answer can be expressed as
\[
 \frac{4\hbar a^3}{(4\pi)^2}
 \int_{\substack{x_0+x_1+x_2=1\\x_j\ge0}}
 \frac{(x_1-1)p\cdot q-x_2p^2}
 {x_0x_1q^2+x_0x_2p^2+x_1x_2(p+q)^2}\,dx_1dx_2 .
\]
This follows from the Feynman shift in the convergent summed graph, not a substitution in separate logarithmically divergent integrals. In particular the ordinary pole and local heat-minus-BMHV coupling shift in this row both vanish. The complete momentum-dependent vertex need not vanish.

## 2. External \(\bar\phi,\Lambda,\Psi\) in the chiral gauge-Yukawa channel

Use \(Y_L=-i\sqrt2 a P_L\), so the tree ordered Hessian is \(\bar\phi\,\Lambda^T C_d Y_L\Psi\), and let \(J=P_L-P_R\). In a triangle the exterior gaugino can only be at one Yukawa, with its scalar and matter fermion internal. For the chiral component in question the external matter fermion can arrive at a gauge current; then the \(\bar\phi\) terminal is either a vector or auxiliary current. If it instead arrives at a Yukawa, the \(\bar\phi\) terminal would be a third Yukawa with no exterior spinor. The two scalar endpoints at the gaugino and matter-fermion terminals would then both be \(\bar\phi\): the propagating scalar is complex and has no such covariance. The two conjugate exterior projections give the conjugate census. A quartic partner for a primitive with two exterior legs needs a matter-fermion slot; the \(W=0\), retained-auxiliary action has no such ordinary quartic. Putting both exterior spinors on one Yukawa gives a bridge. Abelian vector/gaugino self-interactions and Abelian interacting ghost loops are absent.

Take exterior \(\bar\phi(p),\Lambda(r),\Psi(-p-r)\). Route the scalar into the terminal \(\bar\phi\) with momentum \(k\), the vector/auxiliary there with momentum \(-p-k\), and the internal matter fermion with momentum \(k-r\) in the \(\Lambda\)-to-\(\Psi\) Schur kernel. The two possible terminal factors, before the common covariance-derivative minus, are \(a(k-p)_\mu\) and \(-a(k+p)_\mu\), respectively. The sign of the second is fixed by \(\langle V(p+k)D(-p-k)\rangle=+(p+k)/ (p+k)^2\) together with the \(-a D\bar\phi\phi\) current. After the common three denominators, the two-factor mixed-spinor contraction is
\[
 (C_dY_L)(-i\bar{\not{k-r}} C_d^{-1})(-ia C_d\bar\gamma^\mu J)
   =-a C_dY_L\bar{\not{k-r}}\bar\gamma^\mu J .
\]
The last block is the skew transpose of the exterior matter vector-current matrix. The off-diagonal Schur complement is \(+UPU^T\), fixing this sign without any closed fermion-loop multiplier. Combining the bosonic derivative minus and the two terminals gives the ordinary signed summed ordered Hessian
\[
 -2\hbar a^2 C_dY_L
 \int\frac{d^d k}{(2\pi)^d}
   \frac{\bar{\not{k-r}}\,\not p\,J}{k^2(k-r)^2(k+p)^2}.
\]
In heat keep all three original profiles before removing the cutoffs. The sum is again UV integrable, with no hatted tensor. It has the same finite nonlocal value in the two regulators, since it is an absolutely convergent integral at generic physical momenta. This proves zero ordinary pole and zero independent local heat-minus-BMHV shift of the chiral Yukawa coefficient; it does not prove the individual triangles vanish.

## 3. Sign and scope of the local rigid projection

At tree level \(s_\xi\phi\) in \(-aD\bar\phi\phi\) gives \(+i\sqrt2 a D\bar\phi\,\xi\psi\). The \(D\)-term in \(s_\xi\Lambda\) in the chiral Yukawa gives \(-i\sqrt2 a D\bar\phi\,\xi\psi\), with the same field ordering. At local one-loop level in the original coordinates the two ordinary cubic coefficients above are zero, the \(\phi^\ddagger\xi\psi\) coefficient has no primitive, and the Abelian \(\Lambda^\ddagger\xi D\) and \(D^\ddagger\xi\bar\phi\psi\) rows are absent by incidence (their tree rigid terms have only one non-antifield dynamical leg, and the Abelian adjoint BRST vertices vanish). The multiplier has no rigid interaction supplying such a term. The previously fixed finite matter shift multiplies the \(\bar\psi^\ddagger\xi\nabla\bar\phi\) transformation, which supplies a derivative or a vector, not \(D\), in this field degree. The previously fixed matter fermion gauge-current shift also contains \(V\), not \(D\). Thus the local ordinary physical \(\xi D\bar\phi\psi\) projection calls for **no additional relative local polynomial** in this representative. Finite canonical changes can move terms between this projection and auxiliary antifields. This calculation does not assert a finite-scale BV cut identity, cancellation of the full nonlocal \(\xi D\bar\phi\psi\) amplitudes, the \(\xi V\bar\phi\psi\) field-only projection, or the normalized composite \(Q_1\).

[Replay](replay-rigid-matter-auxiliary-cubic.js) checks the signed scalar and Yukawa numerator reductions, all integer routing cases, and the ultraviolet leading-jet negative controls.
