# Independent hatted Clifford reduction in the primitive marked \(g^4\) amplitudes

The scope is the projected \(\bar\lambda+3V\) channel of the
contracted \(bb\) source in the [BMHV calculation](bmhv-bb-full-renormalized.md),
with four-dimensional external indices and \(n=d-4=-2\epsilon\).
This audit tests the scalar hat-factor evaluation, rather than
using the projected Ward polynomial to fix a graph. It retains the
pinned Wick-slot generation, spin-chain construction and scalar
projection on each open hatted spinor word. It does not prove that
one may discard general exterior hatted operator amplitudes.

## Method

First identify the hatted Lorentz indices paired by the vector
metrics or by a selected angular pairing of loop momenta. For
the remaining independent index classes, enumerate their
possible equality patterns as set partitions. A pattern with
\(b\) distinct values occurs \(n(n-1)\cdots(n-b+1)\) times.
For each pattern, multiply the Clifford letters in their actual
order, keeping the canonical product as a bit mask. Inserting
one letter swaps it across every occupied larger label, and an
occupied copy of that letter contributes \(\Gamma_a^2=-1\)
before being removed. The scalar part is zero unless the mask
is empty. Multiply the scalar parts of the spin chains and sum
the pattern weights to obtain an integer polynomial in \(n\).

This is a different reduction from the Wick-pair-matching
loop-count trace formula in the pinned engine. In particular,
the exact test words \(\Gamma_a\Gamma_b\Gamma_a\Gamma_b\) and
\(\Gamma_a\Gamma_b\Gamma_b\Gamma_a\) give \(2n-n^2\) and
\(n^2\), respectively, after summation over \(a,b\);
the two cases cannot be collapsed by guessing the number of
independent Lorentz sums from the number of labels.

The marked source uses both placements of the hatted gaugino
equation in \(bb\). Include all order-\(g^4\) rings, then
identify the six permutations of the three external vector
labels for purposes of this hatted check only. This does not
interchange their momenta or omit attachments when evaluating
an amplitude. The calculation detects 60,192 ordered exterior
attachments, including the six-fold repetition. The resulting
10,032 canonical attachments include 3,492 with a hatted
derivative on a barred exterior field, which is zero. For the
other 6,540 attachments, there are 17,956 fermion-propagator
bar/hat branches. The two scalar algorithms agree on each of
10,680 individual Clifford reductions, 8,064 at constraint rank
one and 2,616 at rank two.

After all hatted angular pairings and empty metric cycles are
combined in their respective branches, 9,148 branches vanish.
There are 8,664 branches containing an \(n\) term and 1,080
containing an \(n^2\) term, including 936 containing both.
There is no \(n^0\) branch. In particular an \(n^2\)-only
branch cannot produce a finite term by multiplying a simple
one-loop UV pole. The nonzero \(n\) coefficient supplies the
usual finite \(-2\) factor; expanding the angular prefactor
around \(d=4\) cannot change it.

For the source-plus-cubic-master-equation-defect sector there
is no compatible primitive ring in this exterior shape. Indeed
the cubic defect vertex consists of three gauginos. It must
carry the only exterior gaugino, so its two internal lines are
gaugino lines. The source has only vector lines. At each other
allowed vertex, with an exterior vector, the two remaining
internal lines cannot join a vector to a gaugino. The vanishing
is therefore combinatorial in this shape, not a numerical
cancellation. It says nothing about reducible bridge graphs.

Run the self-contained checker against the pinned Stage 25
model. The equality-pattern table and counts appear in the
receipt:

```sh
dir=research/physical-vector-sector-20261202
OPENBLAS_NUM_THREADS=1 python "$dir/audit-bmhv-bb-g4-hat-clifford.py" stage25
```

This audits a primitive hatted algebra component of the
\(g^4\) field-sector result. It does not compute the independent
finite source-partner subtraction or restore the full off-shell
BV identity by itself.

## Full primitive amplitude replay with the independent Clifford algorithm

The same partition evaluator can be installed in the
[parameter-first loop integration](bmhv-bb-marked-simplex-reintegration.md).
At \(g^4\) the target local amplitude has degree zero in exterior
momenta, so the shifted-parameter numerator has no retained
parameter dependence and the \(\Delta\)-dependent power
residue does not contribute. The replay combines the propagators
and retains the unique logarithmic radial moment. An auxiliary
infrared mass gives the same UV residue as in the earlier
[four-vector pole check](bmhv-bb-quartic-source-pole.md).

Every nonzero output matches the pinned diagrams exactly:
**588** ordered attachment records, **672** color/polarization
polynomials, no ordinary poles and no primitive bulk-defect
records. The equality test is not an SU(2) sample, a momentum
fit, or merely equality of one summed coefficient. It compares
all graph labels and exact Gaussian-rational entries after
rational recognition. With the already checked color projection
this also preserves the physical \(g^4\) family totals
\(7/6,-19/6,5\), summing to \(3\); it does not identify an isolated
field projection with an exact BV operator.

The faster replay caches the zero-exterior-degree tensor before
relabeling the three external vectors. Each relabeling still
receives its own Wick attachment, exact axis permutation and
color factor. There is only one exterior spinor so this
relabeling does not introduce a Grassmann permutation sign.
The \(g^2\) and \(g^3\) paths keep their independent exterior
momenta and do not use this shortcut.

```sh
dir=research/physical-vector-sector-20261202
OPENBLAS_NUM_THREADS=1 python "$dir/reintegrate-bmhv-bb-marked-simplex.py" stage25 4 /tmp/bb-g4.json --independent-hat
python "$dir/check-bmhv-bb-g4-independent-hat.py" /path/to/pinned/ff4_offshell.json /tmp/bb-g4.json
```

The [comparison input](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/3dbdd6e35494fb3d5fc5061ffeca2ffb8d4c8f4a/stage36/ch3_2_3_5/out/ff4_offshell.json)
is not used during amplitude generation.
