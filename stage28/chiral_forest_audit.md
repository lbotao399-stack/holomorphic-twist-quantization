# Exact diagnostic of the upstream hatted denominator Taylor terms

The new upstream two-loop implementation retains hatted numerator
words and distinguishes internal from outer hatted cycles. The
following defect is separate: its counterterm denominator expansion
omits the hatted components of an outer loop momentum.

The upstream file `stage26/twoloop/eng2.py` is left unchanged. Its
SHA-256 is recorded in `chiral_forest_audit.json`, together with the
actual output of the diagnostic call.

## 1. The actual denominator operation

The forest uses the inner momentum \(k\) and the full outer momentum
\(q\). For an inner denominator it calls `E2.denom` with
`base=(1,0)` and `shift=(0,1,())`. The denominator to expand is

\[
\frac1{(k+q)^2+m^2}.
\]

Its first-order Taylor term must be

\[
-\frac{2\bar k\cdot\bar q+2\hat k\cdot\hat q}
       {(k^2+m^2)^2}.
\tag{1}
\]

The executable diagnostic calls the real upstream implementation
with no physical external momentum and reads all its polynomial
entries. It returns exactly four cross terms,

\[
-\frac{2}{(k^2+m^2)^2}
 \sum_{\mu=0}^3\bar k_\mu\bar q_\mu,
\]

and returns no \(\hat k\cdot\hat q\) term. Its quadratic Taylor
input likewise contains \(-\bar q^2\) and omits \(-\hat q^2\).
The denominator data structure stores eight powers, explicitly the
two sets of four barred loop coordinates. No hatted Taylor nodes
are returned or added to the later hatted pairing graph.

This issue does not arise when the shift consists only of physical
external momenta. It arises in the forest operation because the
momentum external to the inner subgraph is integrated by the outer
loop. The same diagnostic separately calls `prop_num` with momentum
\(k+q\) and confirms that its hatted numerator branch carries the
vector \((1,1)\). Thus the omission concerns denominator Taylor
terms; it is not a claim that the upstream implementation deletes
every outer hatted momentum.

## 2. Exact open self-energy counterexample

Consider the inner bulk subgraph with numerator
\(\gamma^M(\slashed k+\slashed q)\gamma_M\) and denominators
\((k^2+m^2)((k+q)^2+m^2)\). The open Clifford identity, proved in
[chiral_open_selfenergy.md](chiral_open_selfenergy.md), gives

\[
\gamma^M\slashed q\gamma_M=(d-2)\slashed q.
\]

At the pole, the direct numerator term contributes one unit before
this Clifford factor. The denominator derivative contributes
\(-2/d\), because

\[
\int_k\frac{k_M k_N}{(k^2+m^2)^3}\bigg|_{1/\epsilon}
=\frac{\delta_{MN}}4\frac1{16\pi^2\epsilon}.
\tag{2}
\]

For both barred and hatted external momentum components, the
correct pole multiplier is therefore

\[
(4-2)\left(1-\frac24\right)=1.
\tag{3}
\]

With the actual upstream denominator polynomial, the barred result
still equals one. For the hatted component the second term is absent:

\[
\boxed{\text{upstream barred multiplier}=1,\qquad
       \text{upstream hatted multiplier}=2,\qquad
       \text{correct hatted multiplier}=1.}
\tag{4}
\]

These are coefficients of the same complete open spinor, colour
and phase tensor. The original Majorana orientation and the
counterterm sign are fixed independently in
`chiral_open_selfenergy.json`. Equation (4) concerns the pole, so
it does not depend on a choice of finite bulk normalization.

Pairing the existing hatted numerator words correctly cannot supply
the missing term in (1): that term has an additional hatted inner
momentum and an additional hatted outer momentum, which are absent
from the denominator branch passed to the pairing operation.

## 3. A finite nested witness

The omission can affect finite evanescent two-loop coefficients,
even when the final external fields are four-dimensional. A simple
exact scalar tail makes this visible. With \(n=d-4=-2\epsilon\),

\[
\mu^{2\epsilon}\int\frac{d^dq}{(2\pi)^d}
 \frac{\hat q^2}{(q^2+m^2)^3}
=\frac{n}{4}
  \frac{\mu^{2\epsilon}}{(4\pi)^{2-\epsilon}}
  \Gamma(\epsilon)(m^2)^{-\epsilon}.
\tag{5}
\]

Multiply (5) by one inner-loop counterterm factor
\(1/(16\pi^2\epsilon)\). In units \(1/(16\pi^2)^2\), the
coefficient of \(1/\epsilon\) is \(-1/2\), and the finite
coefficient is

\[
\frac{\gamma_{\mathrm E}-\log(4\pi\mu^2/m^2)}2,
\]

where \(\gamma_{\mathrm E}\) is Euler's constant. If the original
source contributes one additional factor \(d-4\), the finite
coefficient becomes exactly

\[
\boxed{
\lim_{\epsilon\to0}
 \frac{d-4}{16\pi^2\epsilon}
 \mu^{2\epsilon}\int\frac{d^dq}{(2\pi)^d}
 \frac{\hat q^2}{(q^2+m^2)^3}
=\frac1{(16\pi^2)^2}.}
\tag{6}
\]

This is a counterexample to dismissing the missing hatted term
solely because it is evanescent. It is a scalar nested witness;
it is not asserted to be the complete field-strength-cubic graph.

## 4. Reproduction and implication

```bash
python stage28/chiral_forest_audit.py --check
python stage28/chiral_open_selfenergy.py --check
```

The diagnostic checks the actual upstream barred Taylor coefficients,
the retained outer hatted numerator vector, the corrected open pole,
and the Laurent coefficients in (5)–(6). The upstream result at two
restricted floating-point momentum configurations is therefore not
a substitute for the missing full open-subgraph test. The forest
must first retain the hatted denominator Taylor terms and reproduce
the same barred and hatted self-energy pole before its resulting
two-loop source coefficient can be assessed.

## 5. Independent review of the replacement Taylor kernel

`stage28/forest_taylor.py` supplies the complete denominator Taylor
polynomial with exact rational coefficients. Its degree count assigns
one to a cross term and two to a squared external momentum. The
coefficient is the original binomial rising factorial multiplied by
the complete multinomial factor, including the factor of two for
each barred or hatted cross term.

I checked this implementation by directly differentiating the full
shifted denominator, independently of its multinomial construction:
all twenty combinations of denominator powers one through four and
Taylor degrees zero through four agree exactly. I also evaluated
every one of its thirty degree-four kernel tensors using independent
Cartesian Gaussian moments with two hatted coordinates and covariance
matrix \(\left(\begin{smallmatrix}2&1\\1&3\end{smallmatrix}\right)\).
All thirty agree with the complete metric-edge contractions. These
checks include mixed hatted cross and square terms, not only the
linear correction in (1).

Each hatted cross or square supplies two explicit momentum nodes
and one metric edge. The nodes retain their exact inner/outer
momentum coefficients and their denominator-line ownership. They
contain no Clifford letter and remain available for sewing to the
original numerator before the open subgraph pole is extracted.

The replacement is currently a reusable kernel. No upstream graph
or forest consumer imports it. The code therefore does not yet
constitute a rerun of the incoming two-loop calculation. Integrating
these nodes into every forest, retaining auxiliary-mass and restoring
counterterms, and recomputing the original source amplitudes remain
necessary. The effect on the requested full \(Q_2\) coefficient is
explicitly uncomputed.
