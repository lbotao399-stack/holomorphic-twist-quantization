# Open color at order g³: full exterior jets of the marked first derivative

This is a Majorana BMHV calculation of the **marked local three-field
amplitude**, not the independently renormalized outgoing source.
Use the Stage 36 convention `exp(S)`, with the same source as in the
[earlier fixed-kinematics color polynomial](relative-open-color-polynomial.md):
\[
 -\tfrac14\big((\nabla_{+\dot1}\widehat f)_A\widehat f_B
             -\widehat f_A(\nabla_{+\dot1}\widehat f)_B\big),
 \qquad \widehat f_A=f_{++,A}+2it\lambda_A^{\ddagger-}.
\]
The rigid ghost is \(\xi=t\xi_0\) on the fixed chiral ray. We extract
its linear coefficient with a physical gluino (all four spinor
components) and two physical vectors, each with its own four
polarizations and its own four momentum components. The source
transfer closes momentum conservation; it is not set to zero.
The amplitude is the coefficient of \(g^3/(4\pi)^2\). For the
literal relative two-\(b\) operator, multiply by \(-1/4\).

Separately evaluate the ordinary derivative and the connection at
site \(A\), with both placements of the hatted Majorana equation of
motion. The ordinary derivative weights each term by the sum of the
momenta of **all** slots on the differentiated letter, also when
this letter is nonlinear or has a hatted cut. The connection is a
separate source vertex: the connection vector can be a loop line or
an exterior spectator. Exchange the open input colors to obtain
site \(B\). This exchange uses that the two input letters are even
and is independent of the exterior-vector exchange. The distinct
bulk three-gaugino mark cannot sit on the primitive ring in this
channel: its two fermion ends must each reach an all-vector source
through an ordinary vector–gaugino vertex and would require two
additional exterior gluinos. The bridge subtraction is not included
in this marked amplitude.

## Independent radial residue

On each graph and for each attachment, combine its \(m\) denominators
first and shift the cycle momentum by the simplex-weighted mean of
the propagator routings. The shifted hat numerator is unchanged since
all exterior momenta are barred. After stripping the rigid ghost of dimension minus one half, the
output has dimension eleven halves. The three exterior fields contribute
seven halves, so the required local coefficient is degree two in
the exterior momenta. With total angular rank \(2j\), including hat
momentum factors, one retains the logarithmic residue for \(j=m-2\) or
the power residue \(-m\) times the simplex variance for \(j=m-1\).
Terms with larger excess have exterior degree at least four and cannot
enter. The variance is
\(\sum_i x_i P_i^2-(\sum_i x_i P_i)^2\), where \(P_i\) is the routing
shift of the \(i\)-th line and \(x_i\) its parameter. This truncation
is performed on the UV Laurent coefficient; it does not take a
massless integral at exceptional external momentum.

The logarithmic numerator and the retained power term are polynomials
of degree at most two in the parameters. Their normalized simplex
average uses weight \(m/(m+1)\) on the centroid and
\(1/[m(m+1)]\) on each vertex. The runner checks the exact second
moments \(\langle x_i x_j\rangle=(1+\delta_{ij})/[m(m+1)]\);
summing one index also checks the first moments. Angular contractions
are made at \(d=4\) after isolating the coefficient of \(d-4\);
its product with \(1/\epsilon\) is \(-2\).
Agreement with the Cartesian propagator Taylor calculation is checked
on rationalized complex coefficients, not by fitting color or momentum
samples. The methods share Wick-slot generation and hatted Clifford
reduction, but not the loop-momentum UV extraction.

## General exterior tensor and a new cancellation

The ordinary derivative gives 110 nonzero ordered graph records and
118 graph/color polynomials; the separate connection gives 26 and 39.
The combined relative amplitude is retained as 28 signed color
contractions with explicit exterior polynomials. The exact fundamental
trace replay (for (SU(N))) gives 40 nonzero trace words and checks
external-vector exchange and open-site antisymmetry. The original
contractions do not require a fundamental trace representation.
The sum of the two *plain* derivatives equals (i) times the sum of
the three external holomorphic components multiplying the separately
computed undifferentiated tensor. This uses the full source transfer,
not an integrated total-derivative quotient.

For example, choose (SU(2)) with (C_{123}=1) and exterior colors
((A,B,C,D,E)=(1,2,1,1,3)), where (A,B) are the open colors and
(C,D,E) label the gluino and the vectors. The coefficient of
(arlambda^1_{dot1}V^1_{+dot1}V^3_{+dot1}(q_{+dot2})^2)
is (-1/48) after the source-site antisymmetrization. The two
gauge–gaugino vertices and one Yang–Mills cubic vertex in the box
give (1/6), the one gauge–gaugino vertex and two Yang–Mills cubic
vertices give (1/16), and the connection triangles with one
vertex of each type give (-1/4). The remaining families vanish
on this coefficient. Thus the graph sum is
(1/6+1/16-1/4=-1/48), or (+1/192) for the literal relative
two-(b) operator. This is a local UV coefficient, not an
evaluation of a massless graph at (p_1=p_2=0).
The chosen color assignment has 48 nonzero local jet monomials,
of which 24 depend on the gluino derivative; these terms
cannot be tested in the earlier (q=0) slice.

## A local bubble check invisible in the zero-gluino-momentum slice

Take the marked bubble with the two vectors exterior at the quadratic
curvature at the source and the exterior gluino at the ordinary hatted
gaugino–vector vertex. Write (q,p_1,p_2) for the exterior momenta of
the gluino and the two vectors, and (C,D,E) for their colors.
The shared spin and polarization factor of the two source placements is
[
 	frac12
  ig(V^D_{+dot1}V^E_{+dot2}-V^D_{+dot2}V^E_{+dot1}ig)
  ig(arlambda^C_{dot1}q_{+dot2}
        -arlambda^C_{dot2}q_{+dot1}ig).
]
The first placement, with the hatted equation on (A), multiplies
this by (q_{+dot1} C_{AIJ} C_{CIJ} C_{BDE}). The second multiplies
it by ((p_1+p_2)_{+dot1} C_{BIJ} C_{CIJ} C_{ADE}).
Thus antisymmetrizing the source sites produces the difference of
the two momentum factors times the difference of the two color
tensors. Both terms would have been lost at (q=0). The result
is checked against the undifferentiated bubble multiplying its
marked letter by the summed slot derivative, independently of the
shifted integration. It is a per-topology check, not a claim about
the coefficient after adding all triangles, boxes, and subtraction
terms.

## Scope of source matching

The differentiated open-color outgoing tree is **not zero**. In
addition to the ordinary adjoint gauge transformation, the rigid
variation of the covariant derivative has a connection term with
two curvature letters and one gluino. Its fixed classical lift can
be paired at the vertex level in the direct-composite prescription,
but this is not a computation of the poles and finite matching of an
independent source multiplet. Neither the known cancellation for
contracted two-\(b\), nor a Cartan null test, substitutes for this
check. The data here give the general physical exterior tensor of
the marked contribution at this derivative and coupling order;
they do not give a full \(s_1\) on the open-color source. The open tensor
is a BV insertion, not by itself a gauge-invariant physical \(Q_1\)
matrix element.

## Reproduction

With the pinned Stage 25/35/36 ring engine at the repository root:

```sh
dir=research/physical-vector-sector-20261202/open-holomorphic-derivative-g3
export PYTHONPATH=stage36/ch3_2_3_5 OPENBLAS_NUM_THREADS=1
bash "$dir/replay-relative-general-jets.sh" /tmp/relative-jets
python "$dir/reintegrate-relative-general-jets.py" connection /tmp/relative-jets/connection-taylor.json --engine taylor
python "$dir/check-relative-general-jets.py" \
  /tmp/relative-jets/relative-partial-A-taylor.json \
  /tmp/relative-jets/relative-partial-A-simplex.json \
  "$dir/out/relative-connection-A-simplex.json" \
  --connection-taylor /tmp/relative-jets/connection-taylor.json \
  --undifferentiated stage36/ch3_2_3_5/out/ff_offshell.json \
  --exhibit --export /tmp/relative-jets/relative-general-exterior-polynomial.json
```

The plain-derivative [graph data](out/relative-partial-A-simplex.json)
and the [connection data](out/relative-connection-A-simplex.json)
keep the per-graph polynomials. The [assembled relative tensor](out/relative-general-exterior-polynomial.json)
contains the source-site difference, with the color contractions
and the complex Gaussian-rational exterior coefficients left explicit.

The independent plain-derivative exports are byte-identical
(SHA-256 `d355eaec7bed33719a7a75cb1e6a00fb2a2a0c6889bf386d7dfb8752c834b1bb`).
The assembled relative tensor has SHA-256
`3e127e5be9f0ae10cef2f07ffb39a3f816a4b7a069d672e6fa5aa40481ddfdfe`.
