# Quartic vertices: analytic check in the manuscript splitting

The companion TeX file proves the classical off-shell quartic component identities for every matter representation, directly from the displayed action and manuscript homotopy. No numerical momentum test, special gauge group, diagonal rescaling or colour cancellation is used.

## Complete vertex list

With the auxiliary fields retained and cubic superpotentials, the only quartic terms are the quartic part of `−κ ff/4` and the quartic part of `−(∇barφ)(∇φ)`.

Their coefficients are `−g² κ CC/4` and `−g² barφ t_A t_B φ`, with the exact indices and full scalar-kinetic expansion written in `quartic-vertex-check.tex`. All other classical terms have arity at most three. The chosen gauge fermion is quadratic, so its antifield shifts are linear and add no quartic interaction.

Eliminating the auxiliaries would produce scalar quartics; these are not vertices of the off-shell presentation used in the split graph proof. Higher-degree superpotentials and arbitrary source or counterterm vertices are outside this check.

## Exact endpoint checks

1. The existing sigma matrices make each Euclidean metric contraction of two vectors pair one `V_+` and one `V_-`. Thus each gauge quartic monomial has two `V_+` factors; each matter quartic monomial has one `V_+` and one `phi`.
2. Both `V_+` and `phi` have zero holomorphic projection. The only potentially projected quartic coordinates are `V_-` in the A sector and `bar_phi` in the gamma sector. There are no B/beta endpoints.
3. The manuscript homotopy annihilates `V_mu, phi, bar_phi`, and none of its coordinate images contains their conjugate antifields. The Wick operator therefore has zero contact contraction at all these endpoints. This uses the full entry list independently reconstructed from the manuscript action in `homotopy-bridge-manuscript.json`, not the historical engine homotopy.
4. The quartic action has no antifields, so its single-vertex BV heat tadpole is zero.

Consequently the quartic instances of Theorem C's B1, B2, T and tadpole hypotheses are proved. A marked heat/contact bubble involving a quartic vertex is zero because that vertex has no contact endpoint.

## Stronger projected-graph vanishing

Every quartic monomial has at least two occurrences with zero ordinary split propagator and zero external projection: `V_+,V_+` or `V_+,phi`. A graph with at most one marked heat line cannot consume both at distinct vertices. A heat self-edge cannot consume them together because both are fields, rather than a field and its antifield. Every such graph with projected external legs vanishes pointwise, with arbitrary colour tensors and loop momenta.

This supplies the quartic dropout directly, without relying on the cubic `V_+ c V_+^ddagger` partner argument.

## Integration labels

- `subsec:quartic-vertex-check`
- `prop:quartic-vertex-check`
- `eq:quartic-offshell-complete`
- `eq:quartic-metric-pairing`

The remaining cubic colour, interacting-coordinate, arbitrary-source and general-counterterm comparisons are unchanged by this finite calculation.
