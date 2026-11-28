# Complete exact leading two-loop cubic-source coefficient

The complete original \(E_{fff}\) and \(\Delta_0\otimes fff\) graph
families, with the prescribed proper forests, have been evaluated at
coupling degree \(g^3\).  Every original Majorana and vector output is
retained.  The \(\Delta_0\otimes fff\) sum is zero.  The nonzero prepared
output is given below, including the terms containing the original
gaugino equation-of-motion factor.

The [source/partner matching theorem](chiral_source_matching.md) identifies
this complete prepared sum, after overall minimal subtraction, with the
selected-rigid-ghost, antifield-degree-zero coefficient of
\(s_2(\mathfrak f^A\mathfrak f^B\mathfrak f^E)\) in the
declared \(b=r_V=0\), zero independent finite source/partner prescription.
This is a specified component of the two-loop source map. Other inputs,
derivative words, antifield outputs and the joint Noether-current
normalization remain outside this result.

## Full original spinor tensor

The source labels are \(A,B,E\).  The external gaugino has colour \(C\)
and momentum \(p\); the external vector has colour \(D\) and momentum
\(v\).  Spinor raising uses the original EPS_UP convention, and
\(V^D_{+\dot a}=\sigma^\mu_{+\dot a}V^D_\mu\).  This expression is an
equality of the complete original \(4\times4\) tensor.

For each colour factor in the table, multiply its listed sign by

\[
\begin{aligned}
&\frac{i g^3}{(16\pi^2)^2}
\epsilon^{\dot a\dot b}p_{+\dot a}v_{+\dot b}
\Bigg[
\frac1{384}
\bigl(\epsilon^{\dot c\dot d}p_{+\dot c}
           \bar\lambda^C_{\dot d}(p)\bigr)
\bigl(\epsilon^{\dot e\dot f}p_{+\dot e}
           V^D_{+\dot f}(v)\bigr)
\\
&\qquad+
\frac{271}{3456}
\bigl(\epsilon^{\dot c\dot d}p_{+\dot c}
           \bar\lambda^C_{\dot d}(p)\bigr)
\bigl(\epsilon^{\dot e\dot f}v_{+\dot e}
           V^D_{+\dot f}(v)\bigr)
\\
&\qquad+
0\,
\bigl(\epsilon^{\dot c\dot d}v_{+\dot c}
           \bar\lambda^C_{\dot d}(p)\bigr)
\bigl(\epsilon^{\dot e\dot f}p_{+\dot e}
           V^D_{+\dot f}(v)\bigr)
\\
&\qquad+
\frac1{24}
\bigl(\epsilon^{\dot c\dot d}v_{+\dot c}
           \bar\lambda^C_{\dot d}(p)\bigr)
\bigl(\epsilon^{\dot e\dot f}v_{+\dot e}
           V^D_{+\dot f}(v)\bigr)
\Bigg].
\end{aligned}
\]

The internal colour indices \(x,y\) are summed independently in each row.
No Jacobi identity, colour trace or rank specialization has been used.

| Original colour factor | Sign |
| --- | ---: |
| \(\sum_{x,y}F_{ACx}F_{BDy}F_{Exy}\) | \(+1\) |
| \(\sum_{x,y}F_{ACx}F_{Bxy}F_{DEy}\) | \(-1\) |
| \(\sum_{x,y}F_{ADx}F_{BCy}F_{Exy}\) | \(-1\) |
| \(\sum_{x,y}F_{ADx}F_{Bxy}F_{CEy}\) | \(+1\) |
| \(\sum_{x,y}F_{Axy}F_{BCx}F_{DEy}\) | \(-1\) |
| \(\sum_{x,y}F_{Axy}F_{BDx}F_{CEy}\) | \(+1\) |

Before overall minimal subtraction, the pole for each row is its same
sign and colour factor times

\[
-\frac{7i g^3}{288\epsilon(16\pi^2)^2}
\bigl(\epsilon^{\dot a\dot b}p_{+\dot a}v_{+\dot b}\bigr)
\bigl(\epsilon^{\dot c\dot d}p_{+\dot c}
           \bar\lambda^C_{\dot d}(p)\bigr)
\bigl(\epsilon^{\dot e\dot f}v_{+\dot e}
           V^D_{+\dot f}(v)\bigr).
\]

Overall minimal subtraction removes this pole without supplying an
overall finite term in this graph prescription.  Every finite
auxiliary-mass logarithm and every zeta coefficient cancels.  The
undotted-gaugino entries, external bidegrees \((0,4),(4,0)\), and the
third displayed Lorentz coefficient are exactly zero.

## Completeness and exact reconstruction

The audit accounts for all 25,968 original \(E_{fff}\) contractions and
all 576 original \(\Delta_0\otimes fff\) contractions.  There are 7,362
representatives under exact ordinary-action integration-variable
relabellings.  Of these, 4,341 have an explicit hatted derivative on a
physical external field, and 1,335 contain a massless polynomial
self-edge.  Both are proved original-dimensional-regularization zeros.

The remaining \(E_{fff}\) representatives form 269 six-member orbits
under permutation of the three source factors.  Each source permutation
explicitly transports all free source colour labels.  The remaining
72 action-breaking representatives are computed directly.  The
independent canonicalization and Taylor-bound certificate has 17,189
exact checks.  The largest inner UV Taylor degree is four.

The tensor computation uses

\[
p=(1,0,0,0),\qquad v=(0,0,1,0).
\]

These momenta obey \(p^2=v^2=1\), and their plus-spinor determinant is
nonzero.  The independently proved complete local Lorentz basis has
four coefficients for each original colour tensor.  Exact coefficient
recovery checks all 16 original tensor entries at **each** external
bidegree, including both equation-of-motion structures.  There are 960
exact reconstruction identities.  No external-state condition is
imposed.

The complete audit is stored losslessly in
[two_loop_exact_all.json.gz](two_loop_exact_all.json.gz).  Its
uncompressed SHA-256 is

    b5a7a75e78a39b4e3bae72c2528637ae8809d1e7bcefb27276826d2c6504b186

The readable coefficient file
[two_loop_exact_coefficients.json](two_loop_exact_coefficients.json)
contains the six colour factors, all four full spinor expressions, the
pole and finite coefficients, and all reconstruction checks.

## Reproduction

The fresh complete run uses no checkpoint amplitudes:

    python stage28/two_loop_exact_orbits.py --check --workers 4
    python stage28/two_loop_exact_reconstruct.py --check

The original one-loop comparison, selected two-loop source forest,
complete Majorana-slot checks and denominator repair remain separately
executable as described in
[two_loop_exact_engine.md](two_loop_exact_engine.md).
