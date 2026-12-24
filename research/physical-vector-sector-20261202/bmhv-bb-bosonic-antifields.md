# Bosonic exterior \(t^2\) rows in the one-loop BMHV \(bb\) insertion

Use the same [source](bmhv-bb-xi2-curvature-terminal.md) and
[shifted BMHV action](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/3dbdd6e35494fb3d5fc5061ffeca2ffb8d4c8f4a/article_current/sec2_primer.tex),
with \(O_b(t)=\kappa^{AB}\widehat f_A(t)\widehat f_B(t)/16\),
\(\widehat f=\bar f_{++}+2it\lambda^{\ddagger-}\),
\(\xi=t\xi_0\), and \(d=4-2\epsilon\).
The linked main-tree pin fixes the action signs for this calculation and the preceding diagram notes; the older bundled article snapshot on this draft branch is not the action reference.
The source, all exterior spins and all exterior momenta use the
manuscript physical projection. Here the only nonzero exterior
legs are **one** vector antifield or auxiliary antifield and
physical barred gauge vectors; no exterior gaugino, \(D\), or
ordinary gauge ghost is allowed. The antighost version of the vector
antifield statement is specified below.

In these projections, all primitive one-loop \(t^2\) marked
and bulk graphs vanish at arbitrary physical external momenta.
In particular this is not a cancellation modulo the free gauge
equation or an evaluation at zero transfer.

## 1. What the shift implies and what is being summed

Set the translation ghost to zero, and write
\(W^{M}_A=V^{M\ddagger}_A+\partial^M c'_A\).
Apart from field-independent terms or terms with nonzero translation
ghost, \(c'\) occurs in the shifted action only through \(W\).
For example the ordinary Faddeev–Popov vertex and the correctly
ordered mixing come from \(-(\nabla_M c)W^M\) and
\(-it(\bar\xi_0\gamma_M\lambda)W^M\), respectively.
Splitting \(c'\) into quantum and exterior components shows that
the exterior \(c'\) slot is obtained from the exterior \(W\) slot
by \(W_\mu(p)\mapsto ip_\mu c'(p)\). This is an insertion identity
before integration, not an equality between gauge and ghost
propagators. The bulk \(\Delta_0\) contains neither \(W\) nor
\(c'\). The \(c'\) covariance is still the ordinary internal
\(c\,c'\) line.

For the marked cut, the possible direct antifield terms in
\(\{S_d,\lambda^{\ddagger-}\}_d\) involving \(W\) or \(D^\ddagger\)
differentiate \(\bar\xi_0\gamma^M\lambda\) or
\(\bar\xi_0\gamma_5\gamma^M\nabla_M\lambda\) in the minus chiral
component. A barred \(M\) has the wrong chirality; a hat \(M\)
gives the rank-one bilinear of the common hat reference spinor
and is zero. This applies also if the derivative lands on the
auxiliary antifield. Gauge variations of the two source factors
cancel in their invariant scalar product. The only marked
vertices left in the two rows are consequently
\(H_f f^{(j)}\), with \(H_f\) the evanescent gaugino equation
variation at degree \(t\), and \(f^{(j)}\) a linear or nonlinear
barred curvature. The unvaried \(2it\lambda^{\ddagger-}\)
cannot supply the specified exterior antifield and has no
interior propagator. The mark always has one gaugino on the loop.

Every vertex on a primitive one-loop cycle has exactly two
internal ends on that cycle. A terminal with only one available
end attaches by a bridge. Such attachments dress lower primitive
vertices in the amputated Ward identity; they are not new
coefficients of the operator. A one-loop bulk-defect subgraph
separated from \(O_b\) by a bridge instead belongs to the
ordinary bulk restoration and is paired with
\(\{S,\delta S_{\rm fin}^{(1)}\}\) in the manuscript's
sourced Ward formula. We do not set an unamputated propagator
times an equation-of-motion vertex to zero.

## 2. One exterior \(W\) and physical vectors

The exterior \(W\) at \(-(\partial c)W\) or
\(-it(\bar\xi_0\gamma\lambda)W\) leaves just one dynamical end.
The only cycle terminal for \(W\) is therefore the BRST
\(-g C(Vc)W\) vertex. Degree \(t^2\) requires one further
rigid insertion in addition to the evanescent mark, supplied
by \(+it(\partial c')\bar\xi_0\gamma\lambda\).
With only exterior vectors, any current on the path from the
marked gaugino to this mixing must have both fermion legs
on the loop and its vector exterior and barred. The mixing
slash cancels the neighboring fermion denominator; on the
transpose-oriented open line it leaves the fixed \(\xi_0\)
column. The sign of that collapse cannot affect this zero.

If there are \(r\) ordinary currents on that path after the
collapse, there are \(r\) remaining fermion slashes and \(r\)
barred current gamma matrices. If \(m\) of the slashes are
hatted, the physical part has \(2r-m\) barred gamma matrices.
Both endpoints are of the same chirality, so \(m\) must be
even. Every hatted slash uses the same loop \(\hat k\) up to
orientation; exterior momentum shifts are barred. The even
product of its hat Clifford matrices reduces to a scalar.
The mark still contributes its one \(\Gamma^a\) (or
\(\Gamma\cdot\hat k\) for the linear derivative), which
has zero same-reference projection. This kills every marked
\(W\) graph before the loop integral, and likewise the projected
exterior \(c'\) graph.

## 3. One exterior \(D^\ddagger\) and physical vectors

The BRST \(g C c D D^\ddagger\) terminal cannot send the
internal \(D\) anywhere on this cycle: \(D\) is Gaussian with
no remaining field interaction at the available rigid degree.
The terminal \(tD^\ddagger\bar\xi_0\gamma_5\bar{\not\partial}\lambda\)
has only one end. The only remaining marked-loop terminal is
\(t g C D^\ddagger V_M\bar\xi_0\gamma_5\gamma^M\lambda\).
Now there is no mixing-propagator collapse. With \(r\) ordinary
currents on the fermion path there are \(r+1\) slashes and
\(r\) barred current gamma matrices. Transposing the terminal
Majorana row through the inverse charge-conjugation matrix puts
\(\gamma^M\gamma_5\xi_0\) at the end of that chain.

- **Barred \(M\).** The number of barred gamma matrices is
  \(2r+2-m\). Thus \(m\) is even, and the single hat matrix of
  the mark is left over just as in the \(W\) case.
- **Hatted \(M\), linear mark.** There are \(2r+1-m\) barred
  gamma matrices, so \(m\) is odd. The mark's own
  \(\Gamma\cdot\hat k\) combines with these \(m\) hat slashes
  to give a scalar. Only the rank-one terminal \(\Gamma^M\)
  remains.
- **Hatted \(M\), connection mark.** There are two hatted
  vector endpoints, one at the source and one at the terminal,
  connected by a vector path possibly carrying ordinary
  all-vector vertices. No exterior vector or momentum has a
  hat component. The tensor with these two open hat indices
  therefore has the form \(a\hat g_{mn}+b\,\hat k_m\hat k_n\):
  the ordinary action uses only metrics and momenta and has
  no hat epsilon tensor. After removing pairs of equal hat
  slashes the spin word is \(\Gamma^m(\Gamma\cdot\hat k)\Gamma^n\).
  Its \(\hat g_{mn}\) contraction is
  \((2-(d-4))\Gamma\cdot\hat k\); its other contraction is
  \((\hat k^2)\Gamma\cdot\hat k\). Both rank-one words vanish
  on the common hat reference spinor.

The parity checks use the actual hatted and barred paths;
the hat-hat case is not discarded by assuming that a physical
exterior vector prevents hatted internal propagation.

## 4. Bulk cycle census and coupling support

At \(t^1\) the bare bulk Fierz vertex has three gaugino ends.
Without an exterior gaugino it cannot lie on a primitive
one-loop cycle. If the extra rigid degree is on a mixing vertex
in a branch, the other two fermion ends necessarily close a
fermion path in the bulk subgraph, separated from the source
by a bridge. At \(t^2\) the bare bulk vertices have a gaugino
or auxiliary antifield. The former cannot occur in the
two exterior rows considered here, and an interior antifield
has no covariance. The \(t^2 D^\ddagger\lambda\lambda\)
bulk terminal with exterior \(D^\ddagger\) can close a
gaugino cycle, but **every** vertex along that cycle has two
gaugino ends. The unvaried degree-zero \(bb\) source has only
vector ends, so it cannot participate in that cycle. Hence
there is no primitive bulk contribution in either row.

For the coupling bound, \(W\) has dimension three and
\(D^\ddagger\) dimension two. A dimension-five local coefficient
after stripping \(t^2\) can thus have at most two or three
exterior vectors, respectively. The ordinary perturbative
one-loop valence count gives \(g^E\) for \(E\) exterior legs;
the lone adjoint terminal gives zero by colour. This completes
\(g^2,g^3\) in the \(W/c'\) family and \(g^2,g^3,g^4\) in the
bosonic \(D^\ddagger\) family. The particular finite restorers
built from \(S_V\) and \(((\gamma_5\xi)\lambda^\ddagger)^2\)
have zero direct bracket with \(O_b\) in their common BV
polarization. These zero results do not claim independence of
arbitrary finite source redefinitions or address rows with
additional exterior ghosts, antifields, or other fields.
The [formal Clifford-word replay](replay-bmhv-bb-bosonic-antifields.py)
checks the chirality filters and the two last contraction rules.
