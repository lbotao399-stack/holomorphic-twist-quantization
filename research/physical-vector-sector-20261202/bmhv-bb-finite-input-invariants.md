# Two finite-input invariants in the physical BMHV two-b Ward comparison

This is a test for a proposed finite **input** redefinition
of the contracted simple-factor source with the bulk
action, output normalization and projection held fixed.
It does not compute an independent finite output source
partner. All statements are pointwise, not modulo total
derivatives, so the insertion transfer is kept independent.

Write \(L=\lambda^{\ddagger-}\), \(V_a=V_{+\dot a}\),
\(\partial_a=\partial_{+\dot a}\) and
\(\ell_a=\bar\lambda_{\dot a}\) for \(a=1,2\) in this note.
The invariant color pairing is \(\kappa\);
\(\widehat f=f_{++}+2itL\), \(bb=\kappa(\widehat f,\widehat f)/16\),
and \(\xi=t\xi_0\). Put
\(E=\nabla_1\ell_2-\nabla_2\ell_1\).
In these conventions \(s_0 V_a=g[c,V_a]-\partial_a c-2t\ell_a\),
\(s_0 L=g[c,L]-iE\), and \(s_0\widehat f=g[c,\widehat f]\).

## Covariant input polynomials

For the homogeneous massless grading the coefficient of \(t^n\)
in a finite degree-zero input has dimension \(4+n/2\),
left weight \(2-n/2\), and ordinary ghost number \(-n\).
Its budget of half the dimension minus weight is \(3n/4\).
Each negative ghost unit costs at least \(3/4\) of this
budget and at least two dimensions. Only \(L\) attains
the \(3/4\) bound. Thus for \(n=1,2\) the negative slots
are exactly one or two copies of \(L\), respectively,
with no compensating ordinary ghost. For \(n\geq3\) the
minimum dimension \(2n\) is already too large.
At degree zero, covariantization of the connection jets
reduces a simple-factor invariant to
\(\kappa(f_{++},f_{++})\): a single adjoint jet has zero
trace. Similarly only \(\kappa(f_{++},L)\) is allowed at
degree one after requiring ordinary local gauge covariance.
At degree two the input is a multiple of \(\kappa(L,L)\).

Put \(X=f_{++}\), \(Y=2itL\). The finite covariant input
\(\big(a\kappa(X,X)+2b\kappa(X,Y)+c\kappa(Y,Y)\big)/16\)
varies into
\[
 \frac t4\,\kappa\big((b-a)X+(c-b)Y,E\big),
\]
because the homogeneous gauge rotations cancel and the
remaining rigid terms on \(X,Y\) are \(-2tE,+2tE\).
The common direction is \(bb\) itself and is closed.
This restricted class neither produces ordinary ghost
derivatives nor changes the derivative on \(L\). It shifts
the ordinary-derivative and gauge-connection terms in
\(\kappa(L,E)\) equally.

## A stronger test allowing gauge-fixed finite inputs

At degree one, the same grading, translation invariance,
and the unbroken dotted spin symmetry leave only the
following three ways to affect the displayed antifield
coefficients, with the commutator color channel understood:
\[
 it\kappa(\partial_1 V_2-\partial_2 V_1,L),\quad
 it\big(\kappa(V_1,\partial_2L)-\kappa(V_2,\partial_1L)\big),\quad
 itg\kappa([V_1,V_2],L).
\]
The dot-spin contraction of two vectors is antisymmetric,
so a symmetric invariant color tensor cannot contribute.
At degree two the only input is \(t^2\kappa(L,L)\).
Terms at degree zero cannot feed the five coefficients below.
All entries are normalized with a common one-loop prefactor
\(g^2 C_{\rm adj}/(4\pi)^2\) factored out and with explicit
\(g\) included in the two connection tensors. The same
linear relations apply order by order if the input
coefficients are formal series in \(g\).

Let \(H_0,H_1\) be the coefficients of the following terms
after additionally factoring \(it\) out of the ordinary-ghost part:
\[
 \kappa(\partial_1 c,\partial_2L)-\kappa(\partial_2 c,\partial_1L),
 \qquad
 g\kappa(L,[\partial_1 c,V_2]-[\partial_2 c,V_1]).
\]
Let \(A,B,C\) be the coefficients of the following
terms after factoring \(it^2\) out of the rigid part:
\[
 \kappa(\partial_1L,\ell_2)-\kappa(\partial_2L,\ell_1),\qquad
 \kappa(L,\partial_1\ell_2-\partial_2\ell_1),\qquad
 g\kappa(L,[V_1,\ell_2]-[V_2,\ell_1]).
\]

| Finite input, in the order displayed above | \(\Delta H_0\) | \(\Delta H_1\) | \(\Delta A\) | \(\Delta B\) | \(\Delta C\) |
|---|---:|---:|---:|---:|---:|
| Derivative on the vector | 0 | 1 | 0 | -2 | 0 |
| Derivative on the antifield | -1 | 1 | 2 | 0 | 0 |
| Two vectors | 0 | -1 | 0 | 0 | -2 |
| Two antifields | 0 | 0 | 0 | -2 | -2 |

In the first row the inhomogeneous twice-differentiated
ghost cancels by commutation of derivatives. In the second
row the differentiated covariant gauge rotation of \(L\)
provides the \(+1\) in the connection ghost entry. The
fourth row is the ordinary derivative and connection in
the same \(E\). The replay verifies each row and its
accompanying fields-only output in exact local jets.

The four rows have rank three, with the fourth the sum of
the first and third. Therefore the following two combinations
are an exact test for whether a discrepancy **in these five
coefficients** can be removed by a finite input change:
\[
 \boxed{A+2H_0,\qquad C-B-2(H_0+H_1).}
\]
A change preserving both can be produced in these five
entries; matching the accompanying field sector is an
additional constraint. In the
[recorded projected representative](bmhv-bb-full-renormalized.md),
\((H_0,H_1,A,B,C)=(1/24,-1/48,5/12,-1/6,-5/8)\),
so the invariant pair is \((1/2,-1/2)\).
The class term alone has this same invariant pair.

These two tests allow noncovariant finite changes and thus
also cover the source-only scalar-pole mismatch using
the verified \(R\). They do not allow finite changes to
the bulk differential or independent output partners.
A disagreement in the invariant pair cannot be absorbed
into the stated input redefinitions; it is a reason to
check the raw amplitudes and the separate subtractions.

[Exact replay](replay-bmhv-bb-finite-input-invariants.mjs)
and [receipt](bmhv-bb-finite-input-invariants-receipt.json).
