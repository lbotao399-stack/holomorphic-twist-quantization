# Three-exterior incoming BMHV form factors at the noncommuting probe

Use precisely the [outgoing probe](open-derivative-g3-outgoing-generic-probe.md)
and its signed completed-curvature convention for the first relative
holomorphic covariant derivative. The insertion is
`-1/4 ((nabla_(+ dot1) fhat)_A fhat_B - fhat_A (nabla_(+ dot1) fhat)_B)`.
The conversion to the literal two-b source is -1/4. All entries below
are in engine units of g^3/(4 pi)^2 with unit rigid coefficient.

Compute the ordinary three-vector source independently for its
partial derivative and covariant connection terms, then replace the
vector in the first exterior slot by its rigid gluino variation.
Also compute the ordinary three-exterior source with one minus
gaugino antifield and two vectors, then sew the **linear** Majorana
Euler vertex to the antifield. In that last row the antifield
can sit in the original source or in the ordinary rigid antifield
vertex. It is never a propagating line. This last row is distinct
from the separate source-independent one-loop bulk bracket.

| Incoming contribution | Nonzero groups | Pole | Explicit hatted finite term | Full ordinary finite, mu^2=1 |
|---|---:|---:|---:|---:|
| Three-vector partial derivative | 30 | 235/8 - 185i/24 | 139/40 - 14i/15 | -18.8941128727 - 6.4606351939i |
| Three-vector covariant connection | 14 | 157/2 + 53i/4 | 119/24 - i/12 | 8.2378864455 - 7.4367989025i |
| Minus antifield, linear Euler sewing | 32 | -709/12 - 293i/12 | -1/2 - i/2 | 31.0093289778 + 6.5457916874i |

The integrated barred pole agrees exactly with the previously
computed analytic incoming tensor on each of the three rows.
The hatted terms are read from separate angular Wick integrations.
An independent parameter-first integration agrees with the scalar
master reduction to within 2.2e-11 for all 76 groups. The complete
amplitudes, vertex labels, external assignments and master routes
are in the [compact table](out/open-relative-g3-incoming-generic-probe-amplitudes.json).

## Nonzero box residual in this incoming subset

**Follow-up:** [the two boxes cancel exactly once the additional
linear source variations are included](open-derivative-g3-ordinary-box-census.md).
The table below is the earlier partial-sum diagnostic, not a
remaining contribution after that larger census.

Subtracting the independently computed ordinary outgoing
form factors leaves the following coefficients for the two
distinct-route scalar boxes (the master names use the canonical
lexicographic six squared route differences):

| Squared differences | Incoming minus outgoing box coefficient |
|---|---:|
| (6,6,10,14,6,26) | -500659/625 + 2171267i/2500 |
| (6,6,14,20,6,26) | -439562/625 + 80263i/1250 |

The lower source-antifield contribution is a two-exterior
one-loop amplitude sewn to a tree Euler vertex. It can have no
four-distinct-route box: after the sewing the two loop-side labels
are the Euler momentum and the spectator momentum, so the
largest number of occupied momentum-injection vertices is three
including the source. A single BV sewing of a quadratic or higher tree source
into a one-loop bulk vertex also leaves at least one spectator
outside the loop, so it has at most three distinct routes in
this exterior channel. The two box coefficients are therefore
a diagnostic of an incomplete ordinary Ward assembly, not a
bulk target that can be supplied by that simple sewing. Audit
the source-dependent graph census and the relation between
the ordinary and marked Ward representations before claiming
cancellation. The imaginary entries here are from the chosen
Euclidean spinor conventions.

## Replay

```sh
export OPENBLAS_NUM_THREADS=1
python replay-open-derivative-g3-incoming-generic-probe.py /tmp/incoming-g3.json \
  --amplitudes /tmp/incoming-g3-amplitudes.json
python check-open-derivative-g3-incoming-generic-probe.py /tmp/incoming-g3.json
```

Compact table SHA-256:
`52cb85422a700d644dc27763994e08b7a4887d1d41fc1a2a8947407f6af34dc4`.
Full unintegrated replay SHA-256:
`c1fbb52028b12406581e73620ea1503d9e3f66bdf9dbee1219f7d745ff6dccf2`.
