# Higher rigid-ghost auxiliary-antifield packets of the marked two-b source

In the projected physical Majorana BMHV Lorenz–Feynman
convention on \(\xi=t\xi_0\), the marked one-loop source has
no local coefficient with an exterior \(D^\ddagger\) at
rigid degree three or four. This is a direct integration
check, not an inference from the previously computed
[degree-two source packet](bmhv-bb-marked-auxiliary.md) or
[degree-two integrated bulk core](bmhv-bb-xi2-auxiliary-antifield.md).

## Exterior packet census

After factoring out \(t^n\), the local coefficient of
\(s_1(bb)\) has dimension \(4+n/2\), left weight \(2-n/2\)
and ordinary ghost number \(1-n\). The auxiliary
antifield has dimension two, weight zero and negative ghost
number one. Every unit of negative ordinary ghost number
costs at least two dimensions (including the two units of
the gauge-ghost antifield). In particular \(n\geq5\) is
excluded for the contracted source, since \(2(n-1)>4+n/2\).
The ordinary antighost \(c'\) has dimension two and left
weight zero in the convention \(c\) has dimension zero.

At \(n=3\) the remaining negative unit can be supplied by
\(D^\ddagger\), \(c'\), or a gaugino antifield.
In the first two cases the remaining dimension \(3/2\)
must be filled by a gaugino. A vector antifield instead
leaves only half a dimension; no positive-dimension field
or derivative can fill it. A gaugino antifield leaves
dimension one, so it comes with a vector or a derivative.
The antifield must then be dotted: two half-integral left
weights sum to an integer rather than the required \(1/2\).
The dotted row carries weight zero and is retained.
At \(n=4\), all dimensions are exhausted by the three
negative units. Besides \(D^\ddagger\), the remaining
slots can be any pair from \(D^\ddagger,c'\), or the
single gauge-ghost antifield \(c^\ddagger\).
Adding a compensating positive ghost would require
more negative units than the dimension budget permits.

## Vertex and coupling census

For the rigid auxiliary antifield the propagating pair on the
cycle is \(V\lambda\) in the vertex
\(D^\ddagger\,\bar\xi\gamma_5\gamma^M[V_M,\lambda]\).
The source is either two curvature factors (for a bulk
defect mark) or either curvature replaced by its hatted
gaugino equation of motion (for an operator cut).
The integrated bulk mark is either the two-rigid-ghost
\(D^\ddagger\lambda\lambda\) defect, or the one-rigid-ghost
three-gaugino defect accompanied by the needed rigid
auxiliary vertices. An external dotted antifield is
produced by its ordinary gauge vertex with a ghost and a
gaugino. A rigid curvature vertex cannot supply it: the
barred and double-hatted spin tensors preserve chirality,
and a mixed tensor has one hat gamma between two physical
hat spinors. The same projection kills the dotted row of
the direct rigid-degree-two gaugino-antifield defect.
The gauge-ghost antifield uses its ordinary two-ghost
vertex; the rigid same-chirality translation bilinear is zero.

Ghost lines can enter or leave the fermionic chain through
the shifted antighost–gaugino mixing of rigid degree one.
An external \(c'\) cannot sit on this two-dynamical-leg
mixing vertex on a primitive cycle; it instead comes from
the ordinary ghost–vector vertex. The derivative-only
auxiliary antifield vertex also cannot lie on a primitive
cycle. There is no interacting auxiliary field line to
carry the \(D^\ddagger[c,D]\) vertex. Every antifield in this source/cut calculation is
an external spectator, not a propagator.

The sum of the dynamical vertex valences minus two is the
number of dynamical exterior legs. Each auxiliary-, dotted-
or gauge-ghost-antifield vertex contributing here adds
one extra \(g\) to that count; the shifted two-leg mixing
adds none. This fixes the coupling orders in the table and
excludes bulk one-rigid-ghost families at degree four when
they require more ordinary ghost vertices than the fixed
order permits. The replay enumerates all cyclic placements
with respect to the marked source and both exterior dotted
spin components.

## Direct result

Counts are ordered Wick attachments with the required
physical exterior species, before summing color or
integrating. The dotted rows are counted for both spin
components before any additional tensor projection.

| Rigid degree | Local exterior packet | Order | Attachments |
|---|---|---:|---:|
| 3 | \(D^\ddagger D^\ddagger\lambda\) | \(g^3\) | 192 |
| 3 | \(D^\ddagger c'\lambda\) | \(g^3\) | 352 |
| 3 | \(D^\ddagger\bar\lambda^\ddagger\) with a derivative | \(g^2\) | 32 |
| 3 | \(D^\ddagger\bar\lambda^\ddagger V\) | \(g^3\) | 512 |
| 4 | \(D^\ddagger D^\ddagger D^\ddagger\) | \(g^3\) | 72 |
| 4 | \(D^\ddagger D^\ddagger c'\) | \(g^3\) | 128 |
| 4 | \(D^\ddagger c'c'\) | \(g^3\) | 224 |
| 4 | \(D^\ddagger c^\ddagger\) | \(g^2\) | 32 |

For all 1,544 attachments, Taylor and shifted-simplex UV
residues agree after Gaussian-rational recognition.
The ordinary pole and the finite \((d-4)\)-times-pole part
each vanish separately on every attachment, without
summing diagrams or reducing color. The outgoing
one-derivative packet is compared coefficient by coefficient
with the two exterior momenta independent. Together with
the lower-degree result this eliminates the primitive local
auxiliary-antifield outputs in the contracted source on
this chiral ray. Reducible bulk restoration, source finite
subtractions and non-auxiliary exterior packets are
separate from this calculation.

[Replay](replay-bmhv-bb-higher-rigid-auxiliary.py) and
[receipt](bmhv-bb-higher-rigid-auxiliary-receipt.json).
