# A finite outgoing convention can remove the Cartan diagnostic

We use the same bare Ward-cut calculation, Stage 36 momentum convention,
and source normalization as [the derivative calculation](README-open-derivative.md).
Only the coefficient linear in the chosen chiral supersymmetry ghost \(t\)
is considered. The relative source is
\[
-\frac14\big((\nabla_{+\dot1}\widehat f)_A\widehat f_B
                    -\widehat f_A(\nabla_{+\dot1}\widehat f)_B\big).
\]
The open-source bare diagnostic gave \(8g^3/(4\pi)^2\) on the mixed-momentum
component. This note shows that it is **not invariant under an
independent finite renormalization of the outgoing operator**. It does
not identify the outgoing counterterm in the prescribed minimal scheme.

## The outgoing classical variation is nonzero before projection

At ghost degree \(t\), in the \(\widehat f\) BV representative,
the curvature letter is closed under rigid supersymmetry but its
covariant derivative is not. The variation of its connection contributes
\(g[Q V_{+\dot1},\widehat f]\), where \(Q V_{+\dot1}=-2\bar\lambda_{\dot1}\)
in this convention. Thus the field part of the outgoing classical
variation is
\[
\tfrac12\,tg
 \big(C_{A c d}\delta_{B e}-C_{B c d}\delta_{A e}\big)
 \bar\lambda^c_{\dot1}\,f_{++}^d f_{++}^e.
\]
This tensor vanishes on the Cartan projection of interest, but its
off-diagonal matrix elements can mix back into that projection.

## A concrete outgoing mixing and its ghost check

For an ordered coefficient tensor with outgoing indices \(c,d,e\), act
on the gaugino slot and each curvature slot with the invariant
adjoint pair exchange. Explicitly multiply the old coefficient by
\[
 C_{c C u}C_{d D u}\delta_{eE}+
 C_{c C u}\delta_{d D}C_{e E u}
\]
and sum over \(c,d,e,u\). The resulting coefficient can be applied
to \(\bar\lambda^C_{\dot1} f^D_{++} f^E_{++}\); the curvature factors
are Bose symmetric. This is local, has unchanged dimensions and
coupling order after multiplying by \(g^2/(4\pi)^2\), and uses only
invariant tensors. In particular it commutes with the adjoint action
of the gauge ghost on the three contracted field legs and on the two
open source indices. No derivative of the ghost occurs in this
check because the output tensors multiply covariant fields at one
point. Coupling to a source in the dual tensor representation gives
zero simultaneous gauge variation.

Set \(C_{123}=1\), \((A,B,C,D,E)=(1,2,3,3,3)\). On the ordered
curvature expression the first exchange has color coefficient zero;
the second has coefficient two. With two external vector attachments,
\(f_{++}^{(1)}(p_i)=-i(p_i)_{+\dot2}V_{+\dot1}(p_i)\). The exchange
therefore contributes \(-2 g^3/(4\pi)^2\) to the same mixed-momentum
coefficient, including both vector attachments. A finite outgoing
redefinition by **minus four** times this exchange (in units of
\(g^2/(4\pi)^2\)) produces \(+8 g^3/(4\pi)^2\) in the renormalized
classical output. That term is *subtracted* from the extracted
one-loop variation.

Equivalently, for a finite change of the composite-operator basis
\(1+\hbar R\), the differential is transported by conjugation:
\(s'_1=s_1+s_0R-Rs_0\). Here the finite change is in the three-field
output, not an adjustment of the two-curvature input. The shift
of \(s_1\) is a commutator, so its linearized nilpotence follows from
\(s_0^2=0\); separate from this, adjoint invariance verifies that the
proposed finite output tensor respects the gauge spurion Ward
transformation. This argument does **not** calculate the complete
ghost and antifield insertions in the original BMHV subtraction scheme.

## Why this is not an ordinary input subtraction

On the complex Cartan probe let the vector have polarization
\(V_{+\dot1}\) with dependence on \(x^{+\dot2}\), let
\(\bar\lambda_{\dot1}\) be constant, and set the other fields to zero.
An exact four-component check gives \(Q\lambda=0\), \(Q\bar\lambda=0\),
and \(Q V\) a constant Cartan-valued vector. The gaugino derivative and
the auxiliary supersymmetry variation are zero. Locally \(Q V\) is a
gauge transformation with a linear Cartan parameter vanishing at the
insertion point. Consequently the chiral variation of any gauge-covariant
**field-only input** mixing evaluated at the probe is zero: this gauge
transformation acts on the local covariant output tensor only by its
parameter value, not by its gradient. This does not classify general
antifield-dependent finite input redefinitions. It separates a concrete
allowed outgoing redefinition from the simpler field-only input
ambiguity.

The result is scheme sensitivity of this specific open-color component.
It supplies no change to the color-contracted class and does not by
itself establish or exclude a genuine three-letter term in the specified
minimal BMHV matching. To determine that representative, one still has
to compute the prescribed renormalization of the nonzero classical
outgoing operator, not just identify an allowed finite change.

Run `OPENBLAS_NUM_THREADS=1 python replay_ff_output_exchange.py` next to
the other replay scripts. The spinor and color checks use exact SymPy
arithmetic and the pinned Stage 36 action.
