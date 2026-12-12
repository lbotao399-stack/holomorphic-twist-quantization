# Ordinary order-five bulk sewings into the nonlinear input source

This is the bulk-side contribution from a one-loop Euler or rigid
endpoint joined by a single leg to the tree relative source, with
one or more external vectors carried by that tree. It uses the
physical Majorana BMHV rules in the fixed open-color SU(2)
projection. Coupling degree on the nonlinear tree is the number of
its spectator vectors minus one. The color of the internal joining
leg is summed before the loop is evaluated. All sampled order-four
tree sewings, including the two-channel endpoint and the lower
nonlinear source, are reproduced exactly.

The primary order-five probe has 21 nonzero tree sewings before
loop contraction: one at bulk valence two, six at valence three,
eight at valence four, and six at valence five. The last six use
spectator slot 1, 3, or 4 (zero-based, gluino in slot 0). Euler
cycles are divided by their actual number of vertices. The rigid
cycle has a fixed vector-antifield root and one zero-degree
ghost–gluino mixing vertex. For the five-field endpoints, the
coupling census includes both cubic-only and one-quartic words.
The necessary internal-species check leaves 28 candidate words
for each channel from 42 Euler and 385 rigid raw words. The filter
retains all 41 previously nonzero order-four word entries and all 32
nonzero order-five lower-endpoint word entries. The filter does not
assume any cancellations after color or Lorentz contraction.

Any route difference within such a loop is the signed sum of
a nonempty subset of its active external legs, after replacing the
joining leg by minus the sum of those active legs. This excludes
the full insertion transfer, since a genuine spectator is absent
from the loop. At this particular projection the stronger check
holds: not even the accidental norm-squared-30 alias appears.
Its only proper subset is (1,3,4), which intersects at least one
spectator in every nonzero tree sewing. The route-support receipt
enumerates every proper subset of the effective bulk packet,
checks its active-leg representation, and finds no squared norm
30 across the 21 sewings. This conclusion concerns only the bulk
sewings specified here, not any other bulk topology.

## Completed lower bulk endpoints

All seven valence-two and valence-three packets have been evaluated.
In literal normalization and units of $g^5/(4\pi)^2$, their
combined Laurent residue is $3+3i$, their explicit hatted finite
term is $-7/2-3i$, and their total finite value at unit scale is

$$
-9.904675272857698-8.534727736911734\,i.
$$

The displayed residue multiplies $1/\epsilon$. The separate
quadrature uses original inverse propagators (including repeated
lines) and independently checks the barred pole and finite part,
then includes the exact hatted local term. At order 88 it agrees
with the reduced subtotal within \`3.28e-8\`. This is a partial
bulk contribution, not a full Ward subtraction or a determination
of the renormalized differential. The four- and five-field bulk
loops are not included.

## Word-level restart of the high-valence calculation

The ordinary bulk replay can now journal each actual vertex word
before reduction instead of requiring an entire Euler or rigid
packet to finish in one run. The journal retains the exact routed
barred and evanescent numerators and independent Cartesian UV
residues. A packet is reduced only after every word has been
assembled, so repeated-denominator soft conditions are tested on
the full packet rather than asserted term by term. The refactored
packet reducer agrees exactly with archived Euler and rigid
valence-three spectator-123 receipts, including all routed
numerators, pole, finite and hatted terms.

For the upper bulk calculation:
```sh
python replay-open-derivative-g5-bulk-word-journal.py out/bulk-upper.json \
  --journal out/bulk-upper.words.jsonl --valence 5 --fast
```
