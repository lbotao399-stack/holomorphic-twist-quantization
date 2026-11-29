# Original-field certificate for the exceptional antichiral contact chain

## Result and scope

For the massless manuscript action with a gauge-invariant cubic
superpotential, an ordinary split-gauge contact line leaving an
antichiral-superpotential vertex cannot occur in a graph with exactly one
marked Batalin–Vilkovisky heat edge whose operator and external endpoints
are the manuscript covariant letters. This holds at every loop order and
for every derivative order. The proof is a finite terminal-field argument
verified from the original action, not an extrapolation from graphs with
at most three vertices.

The full raw contact tree is **nonzero**. It is kept below and in the
certificate. No external field is projected or removed by the calculation.
The endpoint condition is essential: arbitrary sources containing
`phi` or `F^ddagger` are outside this statement. Consequently this is
evidence for D3, not for the unrestricted all-source item B4.

Inputs are the unmodified `stage23/manuscript_cubic.py` action and its
literal free matrices. The selected action uses the original covariant
derivative and antichiral Yukawa ordering. All twelve momentum components
are independent; coefficients belong to
\(\mathbb Q(i,\sqrt2)[q_0,\ldots,q_3,b_0,\ldots,b_3,c_0,\ldots,c_3,g,y,\bar y]\).

## 1. Exact line identities

The ordinary split-gauge numerator is the existing repository matrix
\(G_{\mathrm{split}}=G_H+q^2h\). Its proper-time integration and heat factors
do not change the following zero identities. For **each of the forty
original field and antifield coordinates**, in both orders,

\[
\langle\phi\,\text{coordinate}\rangle_{G_{\mathrm{split}}}=0,
\qquad
\langle F^\ddagger\,\text{coordinate}\rangle_{G_{\mathrm{split}}}=0.
\]

The same rows vanish for the contact numerator \(h\). The only contact
partner of \(\bar F\) is \(F\), with the manuscript coefficient

\[
\langle\bar F\,F\rangle_h
=\langle F\,\bar F\rangle_h=-\frac13.
\]

The full physical heat pairing gives

\[
\langle\phi\,\phi^\ddagger\rangle_K
=\langle\phi^\ddagger\,\phi\rangle_K=-1,
\qquad
\langle F^\ddagger F\rangle_K
=\langle F F^\ddagger\rangle_K=-1,
\]

with no other heat partner for either stranded field. The scalar heat
factor is suppressed identically on every entry of this displayed
numerator table; its omission is not a limiting operation.

The standard-gauge negative control is nonzero:
\(\langle\phi\bar\phi\rangle_{G_0}=1\). Thus the endpoint obstruction uses
the proved split-gauge line identity and cannot be imported to the
standard gauge graph by graph.

## 2. Complete auxiliary-field vertex list

Differentiating the original interaction with respect to \(F\) leaves
only the following two field patterns:

\[
\bar W\text{-independent interaction containing }F:
\qquad
y\,\operatorname{tr}(F\phi\phi),
\qquad
-g\,\operatorname{tr}([c,F]F^\ddagger).
\]

There are no \(F\)-containing pure-gauge or antichiral-superpotential
vertices. The script retains all three placements of \(F\phi\phi\) and
all six ordered placements of \(cFF^\ddagger\), with their coefficients
and Grassmann signs. This is an exhaustive action-derived classification,
not a selected diagram.

For an arbitrary representation and cubic invariant tensor, the first
pattern becomes \(F^I y_{IJK}\phi^J\phi^K/2\) with the tensor convention
chosen in the action; the second becomes the representation action on
\(F\) paired with \(F^\ddagger\). Changing the tensor or the
representation never changes either endpoint pattern. The contact
contraction is the identity on the representation indices. Hence the
terminal argument below is representation-independent. The numerical
colour-ordered tree coefficients in the next section are the manuscript
adjoint benchmark, not a proof by colour sampling.

## 3. Raw contact tree, without an external restriction

Choose the momenta already used by the script:
\(k_1=q\), \(p_1=b\), \(p_2=q-b\), \(p_3=c\),
\(p_4=-q-c\). The first vertex has momenta
\((-k_1,p_1,p_2)\), the second \((k_1,p_3,p_4)\).
The external ordered matrix colours are
\(E_{12},E_{20},E_{03},E_{31}\), with the internal line joining
\(E_{01}\) to \(E_{10}\).

All contact contractions of the first antichiral-superpotential vertex
with the complete second vertex give exactly the three terms

\[
-\frac{g\bar y}{3}\,
\bar\phi(p_1)\bar\phi(p_2)F^\ddagger(p_3)c(p_4),
\]

\[
-\frac{g\bar y}{3}\,
\bar\phi(p_1)\bar\phi(p_2)c(p_3)F^\ddagger(p_4),
\]

\[
-\frac{y\bar y}{3}\,
\bar\phi(p_1)\bar\phi(p_2)\phi(p_3)\phi(p_4).
\]

The contraction with the pure-gauge and with the second antichiral
superpotential is zero. The nonzero expressions above are written to
`audit_contact_chains.json` in full. In particular, the calculation does
not mistake the nonzero tree for a vanishing unrestricted source
amplitude.

## 4. Termination at any loop order

The manuscript letters
\(c\), \(\bar\phi\),
\(\psi_++i\sqrt2\bar F^\ddagger\), and the completed
\(f_{++}\) contain neither \(\phi\) nor \(F^\ddagger\).
Applying covariant holomorphic derivatives inserts only derivatives and
the gauge connection, so it does not introduce either forbidden endpoint.

After the contact contraction, its \(F\) endpoint has only two possible
continuations, by Section 2.

1. **The \(F\phi\phi\) vertex.** Both \(\phi\) legs must be internal.
   Neither can use an ordinary split propagator. A heat edge pairs
   \(\phi\) with \(\phi^\ddagger\), never with the other \(\phi\).
   At least two distinct marked edges are therefore required. The graph
   under consideration has only one.
2. **The \(FF^\ddagger c\) vertex.** The \(F^\ddagger\) leg must be
   internal and cannot use an ordinary split propagator. It consumes the
   marked edge and reaches another \(F\) endpoint. At that endpoint the
   complete action again offers precisely the two patterns in Section 2.
   The first has two \(\phi\) legs and the second has an
   \(F^\ddagger\) leg. Neither can continue, because no marked edge
   remains.

This exhaustion is independent of the number of vertices, loops,
holomorphic derivative insertions, or untouched branches. It also covers
the case where the unique marked edge has already been used elsewhere:
then neither initial continuation can start. It uses no operation on the
external field space.

## 5. What this adds to the contact-line reduction

The already checked manuscript identities in Stage 23 and
`stage24/split_facts.py` give at most one contact endpoint at each cubic
vertex. The two other ordinary/cohomological ends of a contact vertex
annihilate its amplitude except for the antichiral elimination terms or
a vertex incident to the marked edge. Sections 1–4 now settle the
exceptional antichiral branch using a full original-field contraction and
an exhaustive terminal certificate. After excluding that branch, both
endpoints of a surviving contact edge must touch the unique marked edge;
the edge is therefore in the marked bubble. Its complete cancellation is
the Stage 23 marked-bubble identity, with both assignments of the marked
edge checked there.

This supplies an explicit finite certificate for the contact-line part of
the split-to-twisted reduction at every graph length. It does not compute
standard-gauge representative terms, remove the relative-BRST hypotheses,
or establish unrestricted source cancellation. The new certificate is
for the bare manuscript graph rules and the adapted subtraction
prescription that preserves the existing action identities; arbitrary
finite source redefinitions retain their usual separate matching terms.

## Reproduction and audit count

```bash
python stage26/audit_contact_chains.py
```

The run evaluates **720 ordered ordinary-numerator pairings** and
**160 ordered marked pairings**, reconstructs all **nine** ordered
\(F\)-vertex rows, and retains the **three** nonzero raw contact-tree
terms. The exact zero line rows, nonzero standard-gauge control, and
terminal alternatives are asserted. These are finite algebraic checks
underlying the all-length argument; the loop-order statement follows from
the two-case exhaustion, not from the number of checks.
