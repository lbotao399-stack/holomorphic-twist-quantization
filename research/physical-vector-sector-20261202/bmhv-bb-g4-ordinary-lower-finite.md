# Complete ordinary lower-source contribution on the rank-three g4 probe

This calculation keeps the physical rank-three kinematics, dotted
gluino component, vector polarizations and colors $(1,1,2,2)$ of
[the ordinary upper result](bmhv-bb-g4-ordinary-upper-finite.md).
The loop classes in this note are the lower ordinary source
amplitudes with classical nonlinear sewing. They are not the
one-loop bulk action contracted against a tree source.

## Which nonlinear sewings enter

There are two types of lower terms with four physical exterior
fields and one rigid ghost at order $g^4$:

1. Order $g^3$ source diagrams with one quadratic order-$g$
   variation. For a pair consisting of the surviving gluino and
   a vector, the nonlinear Euler variation of the gluino
   antifield sews the three-field diagrams with an exterior
   gluino antifield. For a pair of vectors, the quadratic rigid
   curvature variation and the quadratic vector-antifield Euler
   variation give the gluino-pair and vector-antifield diagrams,
   respectively. The color factors and signs are those obtained
   by the independently checked
   [full-transfer sewings](bmhv-bb-g4-upper-only-boxes.md).
   Merges 01 and 23 vanish by their single commutator.
2. Order $g^2$ two-field source diagrams with the cubic
   order-$g^2$ variation of the vector antifield. At this
   physical projection the only such variation is the Euler
   derivative of the quartic Yang--Mills action with three
   exterior vectors. The explicit projection of that derivative
   in the established Grassmann order is $(0,2,2,-2)$ for the
   open physical vector index. The signed Euler and Grassmann
   factors cancel, as for the quadratic vector Euler term.
   The unsewn antighost variation is linear here and does not
   supply a nonlinear lower term. This restriction is for the
   stated physical exterior fields; it is not a claim about the
   full ghost or antifield sectors.

The Wick replay uses the sewn momenta before integration.
The direct local Taylor/angular replay is performed independently
on the same exterior projections before comparing poles.
Every family pole agrees with its tensor reduction, and the
bubble scale logarithm agrees with the resulting pole.
The computation includes 94 routed numerators, 8,088 barred
Wick attachments and 8,912 local BMHV attachments. The total
lower-source pole is $-24+6i$, and the explicit evanescent
finite term is $-2+i/2$ in engine normalization. All twelve
nonzero lower box coefficients agree with the independent
maximal cuts.

## Triangle checks

Classifying three-route pinches gives 21 possible triangle
distance keys. The conservative support test uses all admissible
pair or triple merges for the lower source and every set of
untouched vector spectators for the bulk. Three lower-source
triple merges allowed by support alone, those containing the
physical gluino, do not actually contribute via the cubic
Euler variation above. There are two upper-only keys, eight
lower-but-no-bulk keys, three bulk-but-no-lower keys and eight
keys with both candidates. This classification concerns
the chosen scalar reduction basis at this kinematic point.

The exact, independently integrated lower coefficients on the
two isolated lower keys include:

| Squared-distance key | Actual lower merge | Signed lower coefficient |
|---|---|---:|
| (2,14,26) | 12 | $-11363/24+7875i/8$ |
| (1,19,26) | 13 | $214931/2160-192767i/5400$ |

All eight lower-but-no-bulk triangle coefficients cancel
against the previously computed upper result, and the two
upper-only keys vanish. No nonbulk triangle residual remains.
The other eleven triangle keys still require a separately
computed bulk amplitude. These checks do not close the full
triangle, logarithmic or local $g^4$ Ward result.

[Triangle support ledger](out/bb-g4-triangle-support.json) ·
[Complete exact lower finite contribution](out/bb-g4-ordinary-lower-finite-combined.json)

    export OPENBLAS_NUM_THREADS=1
    python check-bb-g4-triangle-support.py
    python check-bb-g4-ordinary-lower-finite.py --stage raw
    python check-bb-g4-ordinary-lower-finite.py --stage integrate
    python combine-bb-g4-ordinary-lower-finite.py
