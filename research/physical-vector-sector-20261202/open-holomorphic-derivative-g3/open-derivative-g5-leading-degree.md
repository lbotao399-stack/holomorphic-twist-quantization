# Logarithmic degree of the terminal primitive marked channel

This reduction applies only to the one-dotted-gluino, four-barred-vector
primitive marked relative-derivative channel at order g⁵.
It neither fixes the ordinary source amplitudes nor assigns a value
to the full renormalized differential.

For a primitive cycle with n propagators, count each explicit
barred or hatted derivative once and each internal Majorana propagator
numerator once, in either its barred or hatted branch. The
color-blind slot walk verifies that this total is exactly 2n−4
on every one of the 3,367,488 typed labeled contractions.
The count includes momentum factors on exterior slots. If even
one numerator factor carries an exterior momentum, the loop
degree drops below 2n−4 and its ultraviolet residue is zero.
This proves that only the leading homogeneous numerator and
denominator contribute here. In particular, for an n-propagator
Feynman-parameter integral with numerator loop rank at most 2n−4,
translation to the combined denominator can lower the loop rank
but cannot generate a new ultraviolet residue.

The reduction is applied only to the UV residue multiplied
by a hatted trace; it does not replace the original integral
by a scaleless vacuum integral. The exterior routing of the
original graph is retained. For a leading monomial with barred
component degrees k and hatted degree r, the residue is zero
for odd barred exponents. Otherwise, sum(k)+r=2n−4. The radial
gamma-function factor is (n−1)!/(n−1)!=1, and the normalized
constant Dirichlet moment is one. The remaining factor is the
four-dimensional angular residue
`prod((k_i−1)!!)/(4·6···(2n−2))`, with the standard BMHV hat
pairings kept separately. The audit compares this constant-sector
formula against the shifted-simplex routine on 126 exact
monomials, with nonzero distinct routes for every cycle length.

Using this homogeneity, a leading-degree replay may skip any
Wick contraction with a proper exterior derivative slot after
counting it in the ordered receipt. The order g⁴ option uses
the unmodified integrations with shifted momenta; its residue
has exterior degree one and the g⁵ shortcut cannot be used.

```sh
export OPENBLAS_NUM_THREADS=1
python audit-open-derivative-g5-leading-degree.py
python replay-open-derivative-g4-complete-marked.py 5 taylor /tmp/g5-taylor.json --leading-g5 --workers 3
python replay-open-derivative-g4-complete-marked.py 5 simplex /tmp/g5-simplex.json --leading-g5 --workers 3
diff /tmp/g5-taylor.json /tmp/g5-simplex.json
```

Parallel workers flush completed rows in completion order. The
final JSON is in canonical census order. A new replay can resume
from a matching previous log, choosing separate stdout and old
log files. Do not mix projections or engines.
