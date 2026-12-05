# A second finite cubic bulk defect: the rigid vector–gluino component

In standard unsplit physical heat gauge, take the bulk packet
\(V_1(p_1),\bar\lambda_{\dot2}(p_2),V_0(p_3)\) at colors
\(E_{01},E_{10},E_{00}\). This is a bulk action amplitude,
so \(p_3=-p_1-p_2\); this constraint must not be imposed on the
three independent exterior momenta of the \(bb\) insertion.
The selected rigid supersymmetry ghost is set to one in the
historical BV coordinates.

Write \(L=\log(3/2)\). In \(g^3/(4\pi)^2\) units the finite bulk
defect on this packet is
\[
 i(p_1)_0(L-\tfrac12)+i(p_2)_0(\tfrac12-3L)
 +2(p_2)_3L.
\]
The contribution is the sum of all three marked cuts of the
three-cubic-vertex triangle. Both marks of the cubic/quartic
parallel-edge bubble give zero; the only possible exterior
split places the barred gluino at the cubic vertex because the
bulk quartic contains only vectors. The triangle has no power
terms, and there is no quintic tadpole. The two internal triangle
color routes were independently Wick contracted with full
gauge-fixed vertices, including opposite modes, and with
fused and sequential pair contractions. The reversed loop and
direct Gaussian expansion give 21 symbolically exact comparisons.

There is no inherited \(\{S_3,F_2\}\) contribution in this
component for the pinned bulk bilinear restoring primitive
\(F_2\). It is purely vector quadratic, while the gauge-fixed
cubic \(S_3\) contains no term with a vector antifield, vector,
and barred gluino, as checked on its full vertex export.

## Joint constraints with the separate gauge-ghost component

Take the following three pieces of the classical cubic tree:
the three-vector vertex, the vector–gluino current, and the
two-vector/left-gluino-antifield vertex. Their variations on
this packet, after stripping \(g\), are
\[
\begin{split}
&-i(p_1)_0+i(p_2)_0,\qquad
 i(p_1)_0-(p_2)_3,\qquad
 -i(p_2)_0+(p_2)_3 .
\end{split}
\]
The complement of these pieces of the actual classical vertex
has zero variation on the packet. In an ansatz using these
three terms, call the relative coefficients \(x,y,z\). The
exact polynomial constraint is \(x=z-3L+\tfrac12,\ y=z-2L\).
This is a fit to specified tree tensors, not an assertion that
these exhaust the possible gauge-fixed finite BV functionals.

For the [separate ghost–gluino defect](heat-bulk-g3-ghost-gaugino-finite-defect.md),
the same current coefficient is \(y=a-8L\) and both gluino
ghost-antifield coefficients are \(a\). Thus one joint ansatz
for the two projections has
\((x,y,z)=(a-9L+\tfrac12,\ a-8L,\ a-6L)\).
Substitution checks both complete projected polynomials for
every \(a\). The remaining common shift includes a [finite
coupling convention](heat-bulk-g3-finite-coupling-direction.md).
The other bulk sectors and the finite input/output matching
have not been closed.

Run the marked triangle script with `--rigid` and with
`--rigid --reverse`, the bubble script, and the two fit/check
scripts in the same directory as the archived evidence.
