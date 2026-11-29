# Stage 27: full formal matching, arbitrary sources, and matter in BMHV

**Repository score: 70 → 76.** This exceeds the requested target of 75.
The original 28 weights are unchanged. No write-up or reproducibility
point is added.

After integration of the concurrent Stage 26 derivative and adjoint-matter
contribution, the reconciled repository score is **76.5/100**. Its broader
partial superpotential evidence adds 0.5 to E3; the table below records
Stage 27's own 70-to-76 change. The [integration review](independent_review.md#concurrent-upstream-integration)
retains all incoming work while leaving C3 and E2 partial for their
specific remaining gaps. Both original Stage 26 guides are preserved
in the [combined index](../stage26/README.md).

| Item | Before | After | New evidence |
| --- | --- | --- | --- |
| B3 Formal coupling matching | 3/4 | 4/4 | Complete formal flavour orbit, quantum homotopy and compatible stabilizers |
| B4 All-source comparison and explicit remainder | 1/5 | 5/5 | Local contraction on every original polynomial jet; genuine formal source maps; every contact operation and remainder coefficient specified |
| E3 Matter in dimensional regularization | 0/2 | 1/2 | Direct original completed adjoint source at zero superpotential, including the finite prescription and full connected two-gaugino output |
| All other items | unchanged | unchanged | In particular G remains 2.5/13 and H remains 4.5/5 |

The [independent internal review](independent_review.md) records the
mathematical checks and the gaps corrected during review. It does not
count as external verification under G3.

## 1. Higher coupling coefficients and the full flavour group

[flavour_matching.md](flavour_matching.md) proves necessity and
sufficiency of the full formal flavour orbit for normalized direct
quantizations in the existing massless marginal sector. The proof uses
the complete admissible local generator, including every Dolbeault and
antifield component. It also checks that the mixed anomaly wheel for a
constant flavour generator is a total derivative; the local
flavour-current anomaly is not declared zero.

The result is an exact transformation law for every coefficient, with
the ordering of noncommuting matrix actions retained. It is not a list
of independently meaningful classes in the classical tangent quotient.
The compatible stabilizer equations show, for example, that the
three-adjoint Fermat cubic family has zero formal stabilizer even though
every finite truncation has eight terminal stabilizer parameters.

[flavour_matching.py](flavour_matching.py) independently compares direct
matrix substitution and the ordered exponential on **all eleven cubic
colour-flavour tensors through order six**. It checks the inverse,
composition, ordered factorization, gradient and Hessian chain rules,
and complete stabilizer kernels. [The output](flavour_matching.json)
contains **37 groups and 23,043 exact entries**, with nonzero controls
for incorrect commutation, pullback sign, determinant omission,
degree-dependent kinetic normalization, and the tangent-quotient error.

## 2. Arbitrary original sources and their contact remainders

[all_source_theorem.md](all_source_theorem.md) constructs the contraction
that Stage 23 had assumed for unrestricted sources. On field arity
`m`, the original homotopy is multiplied by a finite interpolation
polynomial in its anticommutator with the original free differential.
This supplies a finite differential operator on every original
polynomial jet. It uses neither a charge half-space nor an inverse
spacetime derivative.

Source products require a second construction. The proof first builds
an actual formal map of source interactions and proves its chain
identity by a coefficientwise fixed-point argument. Its Taylor
extension is therefore a genuine source coalgebra map. A separate
explicit local homotopy is then normalized to the prescribed original
graph comparison. The finite-cutoff Ward exponential, source partitions
and forest subtraction retain every coincident contact coefficient.

The final identity retains both the holomorphic contribution and the
contractible remainder in the original source coordinates. Every
coefficient of its primitive is a finite, specified recursion from
ordinary source graphs. The proof covers all loop orders, all finite
source arities and arbitrary finite jets at each formal coefficient.
It does not equate the raw original variation to the retained answer.

The exact calculations include:

- [all_source_homotopy.py](all_source_homotopy.py) and
  [output](all_source_homotopy.json): all **2,441** tested original
  polynomials of arity at most two, **1,600** complete BV pairs, and
  negative-charge Gaussian homotopies through fourth loop degree.
- [all_source_contacts.py](all_source_contacts.py) and
  [output](all_source_contacts.json): **240** full multiplicity
  coefficients, the actual graded-source sign, a nonzero binary Ward
  contact, and exact heat integrals through seven loops. The proof gives
  the contact coefficient at every loop order.
- [all_source_coherence.py](all_source_coherence.py) and
  [output](all_source_coherence.json): original-field source-block
  identities, nonlinear contacts, quantum remainders and their explicit
  primitives. Omitting binary contacts or treating the unary homotopy
  as a derivation fails.

For two source vertices with one original odd contact and `j` auxiliary
contacts, the loop number is `j`. Their complete finite local coefficient
is

\[
-\frac{i}{\sqrt2}\left(-\frac13\right)^j
\frac{j!}{(4\pi)^{2j}(j+1)^{2j+2}(2j)!}
(\partial^2)^{2j}.
\]

For loop numbers zero, one and two, the coefficients of
`1`, `(partial squared)^2` and `(partial squared)^4` are exactly

\[
-\frac{i}{\sqrt2},\qquad
\frac{i\sqrt2}{3072\pi^2},\qquad
-\frac{i\sqrt2}{40310784\pi^4}.
\]

These nonzero original contact graphs are retained by the theorem.
They are not being mislabeled as the full interacting Ward coefficient.

## 3. Completed matter source in dimensional regularization

[matter_konishi.md](matter_konishi.md) derives the continued matter
action, the completed source's evanescent variation and every breaking
vertex that can enter this channel. For one adjoint chiral multiplet,
at `W = bar W = 0`, it computes

\[
Q_1\operatorname{tr}
 \left[\bar\phi(\psi_++i\sqrt2\bar F^\ddagger)\right]
 \big|_{\bar\lambda\bar\lambda}
=\frac{i\sqrt2g^2}{16\pi^2}
 \operatorname{tr}_{\mathrm{ad}}
 (\bar\lambda_{\dot a}\bar\lambda^{\dot a}).
\]

Both original external spinor indices remain free. The full `4 by 4`
tensor is saved, including every zero entry. The open-colour table is
the 1PI amplitude; the closed-source calculation additionally proves
that every connected bridge graph has zero colour factor.

| File | Exact evidence |
| --- | --- |
| [matter_bmhv.py](matter_bmhv.py) | 94 literal convention, Fierz and original BV-completion identities |
| [matter_konishi_residue.py](matter_konishi_residue.py), [output](matter_konishi_residue.json) | Direct and action-breaking insertions; every original external entry; separate poles and destructive controls |
| [matter_wick_replay.py](matter_wick_replay.py), [output](matter_wick_replay.json) | 192 entries in an independent actual-Clifford contraction, without the ring evaluator |
| [matter_konishi_scope.py](matter_konishi_scope.py), [output](matter_konishi_scope.json) | 276 candidate words; 48 separate sequence-pole checks; 8 ring and 8 colour-zero bridge matchings; finite-restoration/source argument |
| [matter_konishi_compare.py](matter_konishi_compare.py), [output](matter_konishi_compare.json) | 16 full-spinor comparisons and 8 source-normalization identities against the independent heat-kernel result |

The dimensional calculation reads no heat-kernel coefficient. A separate
comparison uses Stage 23's explicit BRST representative correction.
This earns **one E3 point**; E2 remains unchanged. Nonzero superpotential,
general complex representations and the other matter channels remain
open.

## 4. Additional result without score credit

[adjoint_ward.md](adjoint_ward.md) supplies the missing reflection
compatibility of the actual square-zero N=4 gauge and derives the
special-conformal Ward identity from two special-supercharge Ward
identities, retaining the arity-two contact homotopy.
[adjoint_reflection.py](adjoint_reflection.py) passes
[823 exact gates](adjoint_reflection.json) on all 56 original
components, all 62 generators and all 528 odd source pairs.

The full quantum adjointness conclusion still requires a complete
one-loop equivariant quantum master equation for the superconformal
ghost complex. The repository has not supplied that input. **F2 remains
2/3.** The additional conditional result contributes no point to 76.

## Reproduction

From the repository root, using Python 3.12 and
[requirements.txt](requirements.txt):

```bash
python -m pip install -r stage27/requirements.txt
python stage27/run_all.py --check
```

The runner executes all nine certificates in separate interpreters and
requires every complete JSON output to reproduce byte for byte. Tested
runtime: Python 3.12.14, NumPy 2.3.5, SymPy 1.14.0. It includes the
conditional N=4 certificate without counting it toward the score.

The mathematical boundary remains explicit: the relative-BRST and
completed-module issue is B1; evaluated standard-gauge representatives
requested by C3/D4 are separate calculations; the remaining matter and
superpotential channels are E2/E3. No manuscript compilation or external
review point is claimed.
