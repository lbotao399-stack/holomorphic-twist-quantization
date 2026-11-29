# Internal peer review of the other Stage 26 packets

Reviewer: `/root/superpotential_proof`, a separate internal AI agent from
the authors of the source-locality, contact-chain and dimensional-
regularization packets.  This is an internal mathematical/code review,
not external human review and not evidence for G3.

## A3: source locality

**Conclusion: the proposed A3 increase from 2/3 to 3/3 is supported in the
coefficientwise formal domain stated in `source_locality.md`.**

I read the new proof and `source_contact_jets.py` against the existing
`stage22/source-realization-note.tex` and the local-counterterm theorem
restated as `thm:ct` in `monograph/main.tex`.

The important new step is not just replacing a finite space by a union.
The proof establishes that the maps land in finite-jet polynomial
operators at every fixed formal coefficient.  The graph inequality

\[
V_{\rm bulk}\le 2\ell+m-2+\sum_a(2-m_a)
\]

has the correct sign and follows directly from the half-edge count and
connected-loop identity.  Fixed formal coupling degree is essential to
bounding the output field arity as well: all manuscript interaction
vertices have positive coupling degree, and positive-loop counterterm
vertices are bounded by loop order.  These are features of the displayed
action, not new hypotheses introduced to avoid a mixing partner.

Treating low-valence source vertices over the nilpotent source algebra
does satisfy the stated local-renormalization theorem's cubic-modulo-
maximal-ideal condition.  The fixed scalar subtraction prescription
commutes with source substitutions; truncations in source order therefore
agree.  The proof retains higher-source counterterms and invokes local
reconstruction separately from finite-part extraction.  Those two
distinctions are necessary and are correctly made.

The Gaussian formulas also have the correct four-dimensional determinant
power and normalization.  In particular,

\[
\int K_\varepsilon(x)^2e^{p\cdot x}\,d^4x
=\frac{e^{\varepsilon p^2/2}}{64\pi^2\varepsilon^2}
\]

has finite part \((p^2)^2/(512\pi^2)\), and the triangle finite part is
\((p^2+p\cdot q+q^2)^2/(648\pi^2)\).  The code computes moments and
successive Gaussian elimination rather than inserting these numbers as
the contraction output.

I did not independently reprove Costello's local renormalization or
reconstruction theorem.  They are the same cited framework inputs
permitted by the existing rubric.  This review does not support B1, B4,
unrestricted infinite derivative series at a fixed coefficient, or an
infrared limit.  A nonclosed insertion retains its induced differential;
the proof does not incorrectly declare it an anomaly-free deformation.

## D3: exceptional antichiral contact chains

**Conclusion: the proposed D3 increase from 3/4 to 4/4 is supported for
the stated massless cubic bare manuscript graph rules and adapted
prescription already used in the split-to-twisted theorem.**

I read `audit_contact_chains.md/.py` against the complete cubic builder,
the existing contact-endpoint condition and Stage 24's all-loop reduction.
The two terminal patterns containing the auxiliary field are exhaustive:
\(F\phi\phi\) and \(FF^\ddagger c\).  The raw contact contraction
is not zero; the certificate correctly preserves all three resulting
terms.  Its ordinary-line zero rows for \(\phi\) and
\(F^\ddagger\), together with their unique marked partners, give the
following exhaustive one-marked-edge argument:

* the first terminal pattern needs two marked edges;
* the second spends the unique marked edge and reaches the same
  auxiliary endpoint with no marked edge remaining;
* neither a self-edge nor another untouched branch supplies an escape,
  because the two stranded \(\phi\) endpoints are not BV conjugates,
  and the contact endpoint has already been consumed.

The argument is independent of graph length, so it closes the specific
gap left by finite triangle checks.  The representation extension uses
endpoint support, not an inference from one colour evaluation.  Covariant
physical-letter sources contain neither stranded field; arbitrary
sources containing them remain excluded, as the packet states.

I have not established a new statement about arbitrary counterterm
vertices, an arbitrary source prescription, or a massive auxiliary
branch.  Their exclusion is explicit in the packet.  This certificate
adds no independent credit to B4 or to a full raw standard-gauge
two-loop answer.

## Dimensional regularization: current benchmark and remaining bridge

**Conclusion at review time: the exact current-triangle and evanescent
master-integral calculations are useful, but they alone do not establish
the E3 composite-supercharge amplitude.**

I read `dr_matter_current.py` and its generated output.  The Clifford
trace, tensor moments and radial residue are consistent.  In particular
the hatted-momentum triangle integral gives

\[
\lim_{\epsilon\to0}
(-\epsilon)\frac{\Gamma(\epsilon)}{2}\Delta^{-\epsilon}
=-\frac12,
\]

and the vectorlike half-axial numerator has the displayed transverse
epsilon tensor.  I independently checked that numerator with an
eight-dimensional matrix realization of the Clifford algebra:
\(\gamma^\mu\otimes1\) and
\(\gamma_5\otimes\sigma_1\) for one explicit hatted direction,
normalizing the hatted trace to one.  This includes all hatted branches
before expansion, rather than using the program's manually separated
three branches.

There is a concrete matching issue when calling this the raw original
Weyl-matter answer.  Giving both gauge vertices the positive-chirality
factor \((1+\gamma_5)/2\) changes the bare BMHV integrand.  For gauge
indices \(0,1\), the parity-odd coefficient of the hatted momentum
square is

\[
-2\epsilon_{01\rho\sigma}k_\rho(p+q)_\sigma
-2\epsilon_{01\rho\sigma}p_\rho q_\sigma.
\]

For the denominators
\(k^2,(k+p)^2,(k+p+q)^2\), shifting
\(k\mapsto k-(x+y)p-yq\) and averaging on the Feynman triangle gives
\(-\tfrac43\epsilon_{01\rho\sigma}p_\rho q_\sigma\), whereas
the vectorlike half-axial numerator is
\(-4\epsilon_{01\rho\sigma}p_\rho q_\sigma\).
Thus an explicit gauge-preserving finite current prescription is needed
when converting the vectorlike benchmark into a chiral gauge-theory
current result.  This is the current-anomaly allocation issue; it is not
an error in the vectorlike trace or its master integral.

The script itself correctly lists the further uncompleted tasks:
derive the full chiral supersymmetry/BV continuation, evaluate the
\(\bar\phi\widehat\psi_+\) source insertion and the action-breaking
double insertion, and fix the finite supersymmetric current/source
matching.  The classical auxiliary identity does not supply these
quantum steps.  Therefore I do not certify a complete E3 result, E2
matter equality, or a numerical E3 increase from this file alone.
Any revised packet that supplies the matching should receive a separate
review of that new evidence.

### Follow-up produced after this review

The same reviewer subsequently derived the mixed-anomaly finite current
allocation in `superpotential_current_allocation.md/.py/.json`.  Its
non-Abelian counterterm is
\(-\frac1{24\pi^2}\int B\operatorname{tr}_R
(2A\,dA+\frac32A^3)\), with the conventions stated there.  Ten exact
noncommutative exterior-algebra checks verify both variations and the
descent representative.  This is new work by this reviewer, not an
independent review of that new work.  It resolves the anomalous current
allocation issue only; the parity-even BMHV restoration and the
supersymmetric composite-source bridge still require their own evidence.
The conclusion of no E3 score from the current packet remains unchanged.
