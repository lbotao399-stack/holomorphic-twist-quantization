# One off-shell longitudinal Ward coefficient from direct incoming and outgoing poles

This ordinary-pole check is for the first relative holomorphic
covariant derivative in the fixed physical-projected Majorana BMHV
Stage 36 convention. The input and the signed conventions are those
of the [incoming antifield calculation](open-derivative-incoming-antifield-pole.md).
Set \(C_{123}=1\) in \(SU(2)\); the input colors are \(1,2\), and
all three exterior colors are \(3\). Keep a gluino of spin
\(\bar\lambda_{\dot1}\), one longitudinal vector and one vector
polarized along \(+\dot1\). Write \(q,p_1,p_2\) for exterior
momenta. Extract the coefficient of
\[
 \bar\lambda_{\dot1}\,(p_1)_{+\dot1}\,q_{+\dot2}(p_2)_{+\dot2}
             V^{(2)}_{+\dot1}
\]
after \(V^{(1)}\mapsto p_1\). Here \(V^{(2)}\) is the second
vector polarization. This keeps the independent source transfer.
All coefficients below are in units \(tg^3/[(4\pi)^2\epsilon]\).

## Direct field contribution

Before the rigid variation the incoming source has three vector
exteriors. Replace the vector at the gluino leg by the ordinary
BV variation \((s_0 V)_{+\dot1}=-2t\bar\lambda_{\dot1}\);
the polarization mapping is verified from the pinned Majorana
matrices before multiplication with the loop tensor. For this
one coefficient only, the momentum polynomial of the incoming
loop is evaluated with \(p_1=0\) but independent vector
polarization \(V^{(1)}_{+\dot1}\). The final factor
\((p_1)_{+\dot1}\) is supplied by the longitudinal polarization,
not the propagators. Set \(q\) and \(p_2\) along the same
holomorphic null direction, with independent components.
This is a specialization of the local UV residue, not
an exceptional-momentum evaluation of a massless loop integral.

Direct Cartesian Taylor integration of the ordinary pole gives
the following group sums. Cubic and quartic refer to ordinary
Yang–Mills action vertices; the differentiated source is not
counted in that column.

| Differentiated source part | Bulk vertices | Coefficient |
| --- | --- | ---: |
| Plain derivative | Two cubic | \(-5/2\) |
| Plain derivative | Cubic and quartic | \(-4/3\) |
| Plain derivative | Three cubic | \(29/6\) |
| Connection | One cubic | \(-3\) |
| Connection | One quartic | \(-4/3\) |
| Connection | Two cubic | \(5/6\) |

The plain derivative gives \(+1\) and the connection gives
\(-7/2\). No incoming antifield or outgoing Ward coefficient
is used to choose these numbers. A closed gluino or ghost
loop cannot enter this primitive all-vector source channel:
in the absence of exterior ghosts or gluinos there is no
change of species from the source vector lines.

## Ordinary-pole match

The [incoming antifield graphs](open-derivative-incoming-antifield-pole.md)
give \(+7/4\) after the antifield Euler variation on the same
coefficient. The direct [outgoing source graphs](open-derivative-outgoing-gauge-pole.md)
give \(-1/2\) from the rigid and \(-1/4\) from the shifted gauge
partner. The bare coefficients consequently obey
\[
 1-\frac72+\frac74=-\frac34=-\frac12-\frac14 .
\]
The tree bracket of a bulk pole functional with the local source
has zero first variation on this neutral Cartan probe: both
input-colored factors vanish separately, with all their jets,
so varying either factor leaves the other zero. This is not a
projection of a *general* bulk tree bracket to zero.
The [exact comparison](check-open-derivative-neutral-longitudinal.py)
performs the neutral color contraction and Euler/polarization
substitutions on the independent incoming and outgoing tables.

This proves a match of the indicated ordinary \(1/\epsilon\)
longitudinal coefficient. It does **not** establish the general
incoming three-vector tensor, full source-antifield matching,
or the finite one-loop \(s_1\).

## Replay

From the repository root, with the pinned Stage 25/35/36 engine
in place, use:

```sh
dir=research/physical-vector-sector-20261202/open-holomorphic-derivative-g3
export PYTHONPATH=stage36/ch3_2_3_5 OPENBLAS_NUM_THREADS=1
python "$dir/replay-open-derivative-incoming-neutral-vector.py" /tmp/incoming-field.json
python "$dir/check-open-derivative-neutral-longitudinal.py" /tmp/incoming-field.json \
  "$dir/out/open-relative-incoming-antifield-simplex.json" \
  "$dir/out/open-relative-outgoing-rigid-simplex.json" \
  "$dir/out/open-relative-outgoing-gauge-simplex.json"
```

The [Taylor graph output](out/open-relative-incoming-neutral-vector.json)
has 16 plain derivative and 11 connection records (SHA-256
`c0cb2bad472fd7a8a226bba988c94db931254543e2aee3afd571fb194769c9ba`).

Independent shifted-simplex integration produces byte-identical
output for all 27 records. To reproduce the second integration, run
the [two-method driver](replay-open-derivative-incoming-neutral-vector-two-method.py)
with the `--method simplex` option (see the driver's help for the
positional output argument). The checker accepts the simplex table
as its fifth and optional table argument.
