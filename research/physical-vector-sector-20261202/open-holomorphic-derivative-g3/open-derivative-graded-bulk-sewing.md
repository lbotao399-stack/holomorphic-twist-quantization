# Graded bulk sewing and a nonzero finite source Ward diagnostic

Use the [active four-node deformation](open-derivative-active-shape.md)
of the same single-longitudinal SU(3) projection. Include the
ordinary source difference (incoming minus outgoing), the two
projected [ordinary cubic bulk amplitudes](../bmhv-ordinary-cubic-bulk-projection.md),
and the two ordinary quadratic bulk amplitudes sewn into the cubic
tree source. The rigid ghost and the common $g^3/(4\pi)^2$ are stripped.
This is a check of the present set of graphs and source definitions,
not a claim that the sourced Ward identity of the theory fails.

## Exact graded tree and pole checks

Let $a=(q+p_1)_{+\dot1}$, $b=(p_2)_{+\dot1}$, and
$F_2=(p_2)_{+\dot2}V_{+\dot1}^{(2)}-(p_2)_{+\dot1}V_{+\dot2}^{(2)}$.
On this projection $E_1=(p_1)_{+\dot2}\bar\lambda_{\dot1}=1$.
The following three quantities are the tree-source variations:
the vector variation of the cubic field source, the linear
gaugino-antifield variation of the cubic source, and the nonlinear
gaugino-antifield variation of the quadratic source. They are
obtained by inserting the classical tensors into the original
ordered tree terms, not by fitting the one-loop data:

| s | Vector variation | Linear antifield variation | Nonlinear antifield variation |
|---:|---:|---:|---:|
| -1 | -2 - 4i | 2 + 4i | 0 |
| 0 | 2 - 4i | 4i | -2 |
| 1 | 6 - 4i | -2 + 4i | -4 |
| 2 | 10 - 4i | -4 + 4i | -6 |

Their sum is zero at every node, as it must be: the tree outgoing
rigid insertion is a product of two linear curvatures, and one
external vector is longitudinal. The nonlinear antifield column is
$(a-b)F_2/2$; the elementary ordered Majorana Euler vertex evaluates
to $-i$. Its two contributions have the same sign because swapping
the two fermion slots also reverses their color commutator. For the
ordered vector-antifield coefficient the action is written as the
rigid variation followed by the odd antifield, so bringing the
antifield to the first slot supplies a minus sign. Consequently the
computed ordered cubic bulk amplitudes enter the tree bracket with
factors $+i(a-b)F_2/2$ for the Euler vertex and
$-i(a-b)F_2/2$ for the rigid vector-antifield vertex.

The two quadratic bulk residues are $+3$ times their respective
classical tensors on this color line. The replay uses the separately
computed finite factors $\log(\mu^2/q^2)+2$ on the vector variation
and $\log(\mu^2/q^2)+1$ on the linear antifield variation.
The direct sewn bulk residue is $-6(1+s)$, exactly opposite the
ordinary source residue at all four nodes. The full signed pole
vanishes, and the finite source plus bulk result does not change
when replacing $\mu^2=1$ by $\mu^2=2$ within the observed numerical
accuracy.

## Finite result of this check

| Third difference | Value |
|---|---:|
| Ordinary source | -1.307521344490 - 0.535466115768 i |
| Sewn bulk | +0.979291805225 + 0.209518249749 i |
| Remaining difference | -0.328229539265 - 0.325947866019 i |

Independent quadratures agree on the remaining difference within
$4\times10^{-9}$ observed, far smaller than the magnitude of the
residual. It is also unchanged under the scale shift. A separate
audit recomputes every upper genuine bubble directly from its
unexpanded numerator at all four nodes. Combined with the previously
verified lower antifield bubble, all logarithm coefficients and
rational constants agree **exactly** with the source-side formula.
This excludes an error in the use of that bubble formula along
this ray but does not exclude a missing graph outside its census.

The finite discrepancy cannot be removed by tuning a local
counterterm: the third difference kills such a polynomial on this
projection. It is a target for auditing the finite nonlocal
assembly, not a value of $s_1$. In particular, exact cancellation
of all dimensional poles is insufficient to validate this assembly.
A useful further check is reduction to shared scalar denominators
before numerical integration: on each common two-dimensional momentum
plane, angular-average the Cartesian numerator in the orthogonal
complement and use the three inverse propagators to rewrite its
parallel scalar products. This can distinguish missing triangle or
repeated-denominator terms from an erroneous source/bulk pairing.

Replay from the Stage 36 work directory:
```sh
python check-open-derivative-graded-bulk-sewing.py bmhv-ordinary-cubic-bulk-projection-validation.txt open-derivative-active-shape-validation.txt
python check-open-derivative-active-bubble-replay.py
```
