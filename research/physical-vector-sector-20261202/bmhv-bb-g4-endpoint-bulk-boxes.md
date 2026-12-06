# Ordinary BMHV g4 endpoint boxes: independent bulk sewing

This is the endpoint sector of the same contracted $bb$ rank-three
probe used in [the full-transfer calculation](bmhv-bb-g4-upper-only-boxes.md).
The ordered exterior fields are the dotted component 1 barred gluino
and the three vectors. Their Euclidean momenta are
$e_1,e_2,e_3,(1,2,3,0)$, their colors are $(1,1,2,2)$,
and the three vector polarizations are
$(1,1,0,1),(0,1,1,-1),(1,0,1,1)$.
All coefficients use the signed source-engine convention.

## Ordinary bulk form factors

The tree source can retain one physical exterior vector while its
other slot is contracted with the one-loop bulk BV action. Number
the four original legs 0 through 3. For each spectator $j=1,2,3$,
the inserted bulk momentum is minus the sum of the three active
exterior momenta, not the original spectator momentum.
The field at this inserted slot has the spectator color.
The active external gluino comes first among the active legs,
and the color labels of the other fields are also preserved.

Two bulk channels give endpoint boxes:

- The ordinary Euler term has two external Majorana slots, with the
  slot contracted with the source projected onto the minus gluino
  component. The four cubic vertices contain at least two
  gluino-vector vertices; the remaining vertices are cubic gauge or
  additional gluino-vector vertices. The computation includes all
  oriented cyclic starts and divides by four.
- The rigid channel has one external vector antifield and one
  external Majorana field. The gauge antifield vertex fixes the
  cyclic start, so there is no cyclic-averaging factor. In addition
  to this vertex and the shifted antighost/gluino mixing,
  the loop contains a gluino-vector vertex and the two remaining
  cubic gauge, gluino-vector, or ordinary ghost vertices. The
  mixing carries no exterior momentum, so it repeats one route.
  The cut retains the derivative at the double line, not just
  its undifferentiated value.

The linear curvature coefficient of the tree spectator multiplies
the Euler channel by twice itself and the rigid channel by minus
twice itself in this signed convention. The inserted vector
antifield is contracted with the other linear-curvature tensor
evaluated at the opposite of the inserted bulk momentum.
All external color permutations are evaluated directly rather
than inferred using the three-point antisymmetry sign.
At the older three-point calibration probe, the complete
projected Wick numerators agree exactly with the established bulk
program on all four spectator/channel combinations, before any
tensor integration.

Only four distinct routes can contribute an endpoint scalar box.
A bulk loop with at most three momentum-carrying slots cannot give
one, even if a propagator is doubled. Thus lower-valence bulk terms
and trees with more than one source spectator are not needed in
this sector. The nonexceptional box masters are finite;
extra-dimensional numerator factors can contribute local pole
products but do not alter the coefficients of these scalar boxes.

## Reproduction

    export OPENBLAS_NUM_THREADS=1
    python check-bb-g4-ordinary-bulk-endpoints.py --stage calibrate
    for j in 1 2 3; do
      for channel in Euler rigid; do
        python check-bb-g4-ordinary-bulk-endpoints.py --spectator "$j" --channel "$channel" --stage raw
        python check-bb-g4-ordinary-bulk-endpoints.py --spectator "$j" --channel "$channel" --stage cut
      done
    done
    python combine-bb-g4-endpoint-bulk-boxes.py

The raw and cut stages do not read the upper-source targets.
The final comparison only reads the separately computed results.

## Exact result

The six independent bulk cuts retain 7,632 oriented Wick
attachments on the box-capable topologies. Together they reproduce
all five nonzero vector-spectator bulk targets and the two zero
vector-spectator targets. The three gluino-spectator endpoint keys
are zero already in the upper source and receive no bulk term.
All ten endpoint coefficients therefore cancel exactly. For example,
for the squared-distance key $(1,14,17,21,24,1)$, in source-engine
normalization the Euler and rigid bulk coefficients are
$789/2-227i$ and $-405/4+1645i/4$. Their sum
$1173/4+737i/4$ cancels the upper coefficient quoted in the
endpoint ledger, with no lower source term on that key.

The exact per-channel values, total and zero residuals are in
[out/bb-g4-endpoint-bulk-closure.json](out/bb-g4-endpoint-bulk-closure.json).
Together with the 18 full-transfer checks, this closes the entire
28-class scalar box sector on the specified rank-three four-field
projection. Triangles, logarithms, local finite terms and the
counterterm/BV assembly are not implied by box cancellation.

As a separate integration check, the maximal-cut and full
dimensionally regulated tensor-reduction box coefficients agree
exactly on one nonzero routed numerator in every spectator/channel
combination. The three rigid checks include the repeated route.
The six explicit checks are in
[out/bb-g4-endpoint-cut-vs-reduction.json](out/bb-g4-endpoint-cut-vs-reduction.json).

    OPENBLAS_NUM_THREADS=1 python check-bb-g4-endpoint-cut-vs-reduction.py
