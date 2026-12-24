# Neutral \(SU(2)\) source: the ordinary Slavnov identity on the Cartan jet

This specifies an ordinary gauge source extension for the
[finite-epsilon incoming test](incoming-finite-d-check.md). It is not
an outgoing subtraction calculation, nor a claim about every choice
of supersymmetry-source partners.

Let \(s_{\mathrm g}\) denote ordinary gauge BRST at rigid degree zero.
Write the antisymmetric relative operator as
\[
 \mathcal O_{AB}=-\tfrac14\big((\nabla_{+\dot1}\widehat f)_A\widehat f_B
                    -\widehat f_A(\nabla_{+\dot1}\widehat f)_B\big),
 \qquad
 \mathcal O_I=\tfrac12\varepsilon_{IAB}\mathcal O_{AB}.
\]
Couple an independent local dual adjoint source \(J^I(x)\) to
\(\mathcal O_I\) with its antifield term \(J^\ddagger_I s_{\mathrm g}J^I\).
At rigid degree zero \(\widehat f=f_{++}\). The full adjoint
multiplet is retained when forming this identity, even though only
\(J^3\) is used in the projection. \(J\) and its antifield have no
propagators.

Let \(\Gamma_{\mathrm{pole},0}\) be the ordinary one-loop bulk pole
and \(\Gamma_{\mathrm{pole},J}\) the component of the pole functional
linear in \(J\) or \(J^\ddagger\). The ordinary gauge Slavnov identity
at this source order is the vanishing of the sum of the antibracket
of the classical bulk action with \(\Gamma_{\mathrm{pole},J}\)
and the antibracket of the classical source action with the pole
functional. This uses an ordinary gauge Ward-compatible subtraction
of the vectorlike adjoint theory. Source-antifield terms must be
kept through the bracket, not set to zero in the action first.

Choose the Cartan fields of the finite-epsilon test. At rigid degree
zero insert an affine ordinary gauge ghost proportional to the same
Cartan generator, with gradient chosen to produce the rigid vector
variation on that jet. Its Laplacian and every Cartan commutator
vanish. This keeps the elementary Euler and nonminimal variations
zero (in particular the antighost Euler derivative contains
\(\partial^2 c\), not an undifferentiated ghost gradient). Set
\(J^\ddagger=0\), and take \(J^3(x)\) arbitrary with \(J^1=J^2=0\).

The separate Slavnov factors then vanish as follows.

1. The derivative of the classical source action with respect to
   \(J^I\) is the entire antisymmetric \(\mathcal O_I\).
   It vanishes because the two adjoint curvatures are collinear
   in color. This kills the term paired with
   \(\delta\Gamma_{\mathrm{pole}}/\delta J^\ddagger_I\), even if that
   derivative is nonzero.
2. The derivative with respect to \(J^\ddagger_I\) is \(s_{\mathrm g}J^I\),
   which is zero pointwise: the source and the affine ghost commute.
   Its spacetime derivatives vanish too.
3. Every elementary first derivative of the neutral coupling
   \(J^3\mathcal O_{12}\) vanishes on the jet, including Euler
   derivatives after integrations by parts. Every varied product
   leaves one color-1 or color-2 factor, with all jets zero.
   Derivatives of \(J^3(x)\) therefore do not resurrect this term.
   The rest of the elementary derivatives of the source action have
   an explicit \(J^\ddagger\) and vanish as well. This includes the
   bracket of the source action with the bulk pole.

The surviving ordinary Ward condition is the Cartan-gradient
variation of the summed incoming pole, and it is zero. In this
source extension it is the same variation as the projected rigid
variation of the rigid-degree-zero incoming map. For the incoming
map already of rigid degree one, take zero ordinary ghost. The
degree-zero gauge differential can then only act through the
elementary EOM, nonminimal variation, or the source-antifield
terms just tested, all zero on this probe. Thus the incoming tree
bracket at total rigid degree one vanishes. Arbitrary \(J^3(x)\)
ensures this argument keeps the full insertion transfer, rather
than discarding total derivatives.

An isolated outgoing ghost insertion is not the whole linearized
Slavnov identity. Likewise a subset of gauge-fixed incoming graphs
is not by itself a Ward-compatible incoming subtraction. The
source-partner zeros above apply to the specified ordinary adjoint
source and must be rechecked for any larger independently defined
source multiplet. They do not fix the outgoing operator matching.
