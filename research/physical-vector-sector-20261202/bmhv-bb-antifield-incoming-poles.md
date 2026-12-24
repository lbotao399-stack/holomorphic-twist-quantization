# Direct ordinary BMHV source poles with exterior gaugino antifields

Use the physical projected BMHV action and polarization of
[the contracted calculation](bmhv-bb-full-renormalized.md).
The insertion is \(bb=\kappa^{AB}\widehat f_A\widehat f_B/16\),
where \(\widehat f=f_{++}+2it\lambda^{\ddagger-}\), and \(t\)
is the coefficient of the fixed chiral rigid ghost. Write
\(f_{++}=f^{(1)}_{++}+f^{(2)}_{++}\), where
\(f^{(1)}_{++}=\partial_{+\dot1}V_{+\dot2}
-\partial_{+\dot2}V_{+\dot1}\) and
\(f^{(2)}_{++}=g[V_{+\dot1},V_{+\dot2}]\).
The external antifields in this check are the indicated minus
component, with all external momenta kept independent.

The one-loop bare poles of these ordinary incoming 1PI amplitudes
are the relevant tree terms times \(g^2 C_{\mathrm{adj}}/
[(4\pi)^2\epsilon]\) and the following coefficients. These are
diagram amplitudes, not the finite marked \(s_1(bb)\) terms.

| Tree source term being tested | An antifield at the source | All antifields at bulk vertices | Total |
| --- | ---: | ---: | ---: |
| \(4it\,\kappa(f^{(1)}_{++},\lambda^{\ddagger-})/16\) | \(-3/2\) | \(-5/2\) | \(-4\) |
| \(4it\,\kappa(f^{(2)}_{++},\lambda^{\ddagger-})/16\) | \(-3/4\) | \(-9/4\) | \(-3\) |
| \(-4t^2\,\kappa(\lambda^{\ddagger-},\lambda^{\ddagger-})/16\) | \(-4\) | \(0\) | \(-4\) |

The results give ordinary source poles of orders \(g^2,g^3,g^2\),
respectively. The corresponding MS pole counterterms have the
opposite signs. They independently confirm the previously inferred
projected source pole in these channels, including the term with
two antifields.

## Graphs and cancellation

In this polarization an antifield never appears on an internal
propagator. A spectator antifield at the insertion retains
\(f^{(2)}_{++}\), since \(f^{(1)}_{++}\) does not supply two loop legs.
An exterior antifield not attached to the source comes from
the classical rigid action vertex
\[
 -ig\,(\Sigma^{\mu\nu}\xi)_{-}
 C_{ABC}\lambda^{\ddagger-,A} V_\mu^B V_\nu^C,\qquad
 \Sigma^{\mu\nu}=[\gamma^\mu,\gamma^\nu]/4 .
\]
This is a formula in the Euclidean \(e^{S}\) conventions used by the
replay. The Majorana matrices and rigid spinor are taken from Stage 25;
the numerical bulk vertex is not inferred from the source Ward identity.
The barred source starts on two vector lines. With only vector and
antifield exteriors an ordinary ghost/gluino cubic vertex can only have
both non-vector slots internal, so no switch to either such species is
possible on the loop. The ghost–gluino quadratic gauge-fixing mixing
and the antifield vertex with two non-vector slots likewise cannot
attach to the vector ring. Linear bulk antifield vertices have fewer
than two contracting fields. External hatted indices are excluded,
and every internal hatted contribution to this ordinary pole has a
factor \(d-4\).

For the one-antifield/two-field pole let \(p\) enter on the vector and
\(q\) enter on the antifield, and write \(f^{(1)}_{++}(p,V)\) for the
linear curvature Fourier coefficient. In the common tree
normalization, the coefficients of
\(f^{(1)}_{++}(p,V)\) and \(f^{(1)}_{++}(q,V)\) are:

| Order \(g^2\) topology | Vector momentum \(p\) | Antifield momentum \(q\) |
| --- | ---: | ---: |
| Source \(f^{(2)}_{++}\lambda^{\ddagger-}\), ordinary cubic bulk bubble | \(-3/2\) | \(0\) |
| Source \(f^{(1)}_{++}f^{(2)}_{++}\) (both positions), rigid bulk bubble | \(-2\) | \(+1\) |
| Source \(f^{(1)}_{++}f^{(1)}_{++}\), rigid and ordinary cubic bulk triangle | \(-1/2\) | \(-1\) |
| **Sum** | **\(-4\)** | **\(0\)** |

In particular, the cancellation of the derivative on the antifield
is not obtained by setting \(q=-p\). At order \(g^3\), the one-antifield
coefficients by topology are:

| Source and bulk topology | Coefficient |
| --- | ---: |
| \(f^{(2)}_{++}\lambda^{\ddagger-}\), ordinary quartic bubble | \(-3/2\) |
| \(f^{(2)}_{++}\lambda^{\ddagger-}\), two ordinary cubic vertices | \(+3/4\) |
| \(f^{(2)}_{++}f^{(2)}_{++}\), rigid bulk bubble | \(-3\) |
| \(f^{(1)}_{++}f^{(2)}_{++}\) with both source placements, rigid and ordinary cubic triangle | \(+3/2\) |
| \(f^{(1)}_{++}f^{(1)}_{++}\), rigid + ordinary quartic triangle | \(0\) |
| \(f^{(1)}_{++}f^{(1)}_{++}\), rigid + two ordinary cubic box | \(-3/4\) |

For two antifields, the insertion \(\lambda^{\ddagger-}\lambda^{\ddagger-}\)
has no primitive loop. The source \(f^{(2)}_{++}\lambda^{\ddagger-}\)
and one rigid bulk vertex give the entire nonzero pole. The loop
with \(f^{(1)}_{++}f^{(1)}_{++}\) and two rigid bulk vertices has zero
ordinary pole in this component.

## Reproduction and bound of the check

The replay Taylor-expands to degree one or zero as appropriate,
and only keeps the UV logarithm. A common auxiliary infrared mass
can be used as in the [direct quartic check](bmhv-bb-quartic-source-pole.md);
the radial residue is independent of this mass. The angular moments
are evaluated on Cartesian monomials with the common integer scale
192 before rational conversion. The amplitudes are independently
recontracted in exact arithmetic for \(SU(2)\) and \(SU(3)\).
For a simple group the two-color chains reduce to \(C_{\rm adj}\kappa\),
and the three-color chains to \(C_{\rm adj}C_{ABC}\):
the adjoint trace of three factors has no symmetric part, by transpose
and cyclicity, and its antisymmetric part reduces to the trace of two
via a commutator. A three-color chain with a two-cycle is already
reduced by the contraction of two structure constants. Therefore there
is no additional group-invariant tensor in these sectors.

```sh
dir=research/physical-vector-sector-20261202
OPENBLAS_NUM_THREADS=1 python "$dir/replay-bmhv-bb-antifield-poles.py" stage25 /tmp/bb-antifield-poles
node "$dir/check-bmhv-bb-antifield-poles.js" "$dir/replay-bmhv-bb-stage36-exact.js" /tmp/bb-antifield-poles
```

This is a direct result for the specified exterior antifield
components and ordinary poles. It does not subtract the finite
evanescent numerator, evaluate the finite marked BV source partner,
or close other exterior antifield species.
