# One-loop radial adjointness in the square-zero N=4 gauge

## What is proved, and the remaining existence input

For the one-loop equivariant quantization and renormalized local-source
map already used in n4, the two-point Ward identity holds along every
generator of \(\mathfrak{psl}(4|4)\), including \(K_b\). The actual
square-zero gauge admits a reflection-compatible choice of the finite
restoring counterterm. In that choice, with the inner product defined by
the two-point graphs and the existing radial conjugation, the full
one-loop superconformal action satisfies adjointness.

The proof applies to every finite-jet, gauge-invariant local source closed
under the quantum arity-zero differential, coefficientwise in the formal
coupling. There is no upper derivative or letter-number cutoff. It does
not define a supercharge by taking an adjoint and does not define the
one-loop Gram matrix by solving an adjointness equation.

The two missing arguments are:

1. The local \(K\) Ward identity follows from two convergent special-
   supercharge Ward identities and the **full arity-two local homotopy**.
   The infrared-divergent \(K\)-inserted two-point cochain is never assigned
   an unjustified limit.
2. Reflection compatibility is established for the reduced non-minimal
   pair, the square-zero gauge, the complete classical sources, and then
   the interacting renormalized graph expansion. The finite restoring
   counterterm is constructed by an allowed one-loop averaging operation.

The one-loop equivariant quantum master equation used here is the
**hypothesis** in n4/definitions.md, §2, and in
n4/inner_product/ward_identity.md. Those files define an equivariant
quantization and use its local representatives; they do not prove that
the complete 62-ghost restoring equation has a solution. The retained
N4 engine checks selected families, and its README explicitly declines
broader quantum-closure claims. The N1 super-Poincare existence theorem
in Stage 22 does not by itself supply the extra superconformal ghosts.

Consequently the quantum conclusions below are conditional on a
one-loop equivariant quantization with the stated local representatives.
The 823 original-tensor identities and the implication from the complete
quantum master equation to the missing \(K\) Ward identity are proved
here. A complete equivariant anomaly-cohomology theorem or an exact
restoring-counterterm certificate is still required before this file
can justify full F2 credit. No finite-family closure test is substituted
for that missing input.

## 1. The non-minimal reflection phases

Keep the reflection of the original fields and antifields from
n4/definitions.md. The reduced pair in the square-zero gauge must transform
as

\[
\boxed{
(\Theta_n\bar c)(x)=-\overline{\bar c(r_nx)},\qquad
(\Theta_n\bar c^*)(x)=+\overline{\bar c^*(r_nx)}.
}
\]

These signs are forced by the actual ghost propagators and odd-order
reversal. Their numerator coefficients are

\[
\langle c\,\bar c\rangle=-1,\qquad
\langle\bar c\,c\rangle=+1.
\]

Reflection reverses the two odd factors. Since \(c\) has reflection phase
\(+1\), the phase of \(\bar c\) must be \(-1\). The opposite antifield phase
then agrees with the odd BV pairing and makes the reduced quadratic term
\(-\tfrac14\int(\bar c^*,\bar c^*)\) invariant.

The gauge-fermion change is

\[
A^*\longmapsto A^*-d\bar c,\qquad
\bar c^*\longmapsto\bar c^*+d^*A|_V.
\]

Both expressions transform in precisely the same way as the fields on
their left. Thus this canonical change commutes with reflection. This
step is necessary: reflection of the former 54-component gauge does not
by itself establish reflection of the 56-component square-zero gauge.

### Exact verification in the original matrices

The code adjoint_reflection.py imports the literal free complex,
gauge-fixing operator, Clifford matrices, and equivariant source
polynomials from n4/gauge_fixing. Every momentum component remains an
independent symbol. For each coordinate reflection it checks:

- involutivity on all 56 components;
- the parity-correct intertwining of the full \(Q\) and \(Q^{GF}\);
- commutation with the gauge-fermion change;
- the odd heat-kernel pairing and the complete Wick propagator, including
  the ghost line;
- invariance of the scalar heat-kernel factor.

It also checks the original free action; all 62 arity-one generators;
all 528 unordered odd-generator pairs in \(S^{(2)}\), including
\(-\int(\bar c,u_{12}(\bar c))\); all ten Yukawa tensors; and all 45
bivector tensors in the nonlinear odd source. The nonabelian colour
tensor is real in the compact convention and is unchanged. The purely
bosonic curvature terms transform by the ordinary orthogonal tensor
identity. These checks cover the interacting source vertices as well as
their quadratic parts.

The certificate has **823 exact gates**. Changing the antighost phase
breaks the Wick-propagator identity. No numerical momentum evaluation,
tolerance, or rational reconstruction enters.

## 2. From the tensor identities to renormalized interacting graphs

Reflection acts on a functional by conjugating its coefficients and
reversing its odd factors. The verified source identities are

\[
S^{\Theta_n}=S,\qquad
S^{(1)}(X)^{\Theta_n}=(-1)^{|X|}
S^{(1)}(X^{\dagger_n}),
\]
\[
S^{(2)}(X,Y)^{\Theta_n}
=S^{(2)}(Y^{\dagger_n},X^{\dagger_n}).
\]

Reflect the integration point of every vertex and reverse the ordered
odd contractions of a graph. The integration measure has unit absolute
Jacobian. The propagator and heat-edge identities identify every
reflected edge with its original edge. The displayed source identities
identify each reflected vertex, including vertices from the gauge
fermion and \(S^{(2)}\). The odd reversal supplies exactly the Koszul sign
already in the original Wick contraction. Therefore reflection is a
bijection of the **complete** regulated graph sum:

\[
W(P(\varepsilon,T),J)^{\Theta_n}
=W(P(\varepsilon,T),J^{\Theta_n}).
\]

This equality includes the actual interacting action; it is not inferred
from reflection of the free propagator alone. It holds with arbitrary
nilpotent local sources, since their vertices participate in the same
graph bijection.

The singular subtraction functions in this scheme,
\(\varepsilon^{-m}\log^k\varepsilon\), are real. Extracting their
coefficients commutes with reflection. The same is true of the
counterterms differentiated with respect to an arbitrary local source.
Consequently the singular counterterms and the one-loop obstruction
transform with the same cochain reflection as the action.

At one loop the restoring equation is linear:

\[
sF_1=\mathrm{Ob}.
\]

Reflecting every cochain argument with the signs displayed above carries
a solution into another solution. Hence the **concrete allowed finite
prescription**

\[
\boxed{F_1\longmapsto
\tfrac12\bigl(F_1+F_1^{\Theta_n}\bigr)}
\]

still solves the same equation and is reflection compatible.
Power counting, locality, the coupling order and Weyl weights are
preserved. The minimal finite operator prescription \(\psi=0\) is
already reflection compatible. More general finite source prescriptions
may be averaged in the same way.

This operation is performed on the restoring local functional before
computing either supercharge. Their one-loop components continue to be
the independently defined defect-graph components of \(L\). In
particular, \(S_1\) is not assigned the value \(-Q_1^{\rm adj}\).
The prescription also retains \(P_1=M_1=R_1=0\), since reflection maps
each of those generator subspaces into itself. In the outer direction
of n4/definitions.md it sends its coefficient to
\((a-\bar a)/2\), precisely the reflection-compatible condition
\(\bar a=-a\).

The uniqueness of a local representative now transports reflection from
the graph-renormalization map to \(L\). Two representatives obtained by
reflecting before or after the flow have identical effective
insertions at every finite \(T\), so they coincide. This establishes
reflection compatibility of the one-loop transformations and of the
independently defined two-point form.

## 3. Closing the missing \(K_b\) Ward identity

Write the arity components of the existing local quantum differential
as \(\Lambda^{(0)},\Lambda^{(1)},\Lambda^{(2)}\), in the notation of
n4/definitions.md. All equalities in this section are modulo
\(\hbar^2\).

Let \(O_1,O_2\) be the original local sources with disjoint supports and
\(\Lambda^{(0)}O_1=\Lambda^{(0)}O_2=0\). Their Grassmann parities are
retained. For a special-supercharge parameter \(\eta\), the proved
convergent Ward identity is

\[
\big\langle\Lambda^{(1)}(\eta)O_1,O_2\big\rangle
=-(-1)^{|O_1|}
\big\langle O_1,\Lambda^{(1)}(\eta)O_2\big\rangle.
\]

The arity-one part of \(L^2=0\) says that applying
\(\Lambda^{(1)}(\eta)\) preserves quantum arity-zero closure. Its local
action preserves support. Therefore the same Ward identity applies
again with \(\Lambda^{(1)}(\eta')O_1\) as an insertion. Keeping the changed
parity explicitly gives

\[
\begin{aligned}
\big\langle
\Lambda^{(1)}(\eta)\Lambda^{(1)}(\eta')O_1,O_2
\big\rangle
&=-(-1)^{|O_1|+1}
\big\langle\Lambda^{(1)}(\eta')O_1,
\Lambda^{(1)}(\eta)O_2\big\rangle\\
&=-\big\langle O_1,
\Lambda^{(1)}(\eta')\Lambda^{(1)}(\eta)O_2
\big\rangle .
\end{aligned}
\]

Add the equality with \(\eta,\eta'\) exchanged. The anticommutator
therefore satisfies the ordinary even-generator Ward identity.

At **finite** transfer endpoint, the arity-two component of the actual
one-loop equivariant master equation is

\[
\{\Lambda^{(1)}(\eta),\Lambda^{(1)}(\eta')\}
+\Lambda^{(1)}([\eta,\eta'])
=[\Lambda^{(0)},\Lambda^{(2)}(\eta,\eta')] .
\]

The right side is the local contact homotopy. It has not been set to
zero. On a closed source it is an arity-zero exact insertion:

\[
[\Lambda^{(0)},\Lambda^{(2)}(\eta,\eta')]O_a
=\Lambda^{(0)}
\bigl(\Lambda^{(2)}(\eta,\eta')O_a\bigr).
\]

The arity-zero two-point Ward identity, with this local primitive as
its source, gives

\[
\big\langle
\Lambda^{(0)}(\Lambda^{(2)}(\eta,\eta')O_1),O_2
\big\rangle=0,
\]
\[
\big\langle
O_1,\Lambda^{(0)}(\Lambda^{(2)}(\eta,\eta')O_2)
\big\rangle=0.
\]

This uses the arity-zero two-point graph of the local homotopy source.
It does not take the large-\(T\) limit of the arity-two
\((\eta,\eta')\)-inserted cochain. The two objects have different infrared
behaviour. Since the supports of \(O_1,O_2\) are disjoint, no diagonal
contact distribution between the two marked source locations survives.
All same-location contact terms are precisely the retained
\(\Lambda^{(2)}\) term.

Combining the equalities yields

\[
\boxed{
\big\langle\Lambda^{(1)}([\eta,\eta'])O_1,O_2\big\rangle
+\big\langle O_1,\Lambda^{(1)}([\eta,\eta'])O_2\big\rangle=0 .
}
\]

The literal spinor brackets obey

\[
[\eta,\eta']=K_{-\Gamma(\eta,\eta')|_V}.
\]

The exact certificate checks this polynomial vector-field identity on
all 136 pairs of the 16 special-supercharge basis directions and verifies
that their \(K\) parameters have rank four. Thus the boxed Ward identity
holds for **every \(K_b\)**. The result follows from the actual
superconformal source algebra and the local master equation, without
evaluating the divergent \(K\)-inserted cochain at \(T=\infty\).

## 4. All finite jets and the radial transport

The preceding proof is an identity of maps on local sources. For any
chosen finite-jet source, each Ward application, homotopy insertion and
subtraction involves only finite jets at every fixed formal coupling and
loop order. The finite-source construction of stage26/source_locality.md
is compatible with adjoining these sources. No fixed truncation of the
jet algebra is required.

Reflection of an arbitrary derivative follows by the chain rule. Each
derivative along the reflected coordinate contributes its sign, exactly
as in reflected_polynomial. The graph argument consequently applies to
all derivative descendants and all finite products, including
multi-traces and finite gauge rank. The 823 finite tensor checks establish
the original tensor identities used in this argument; they are not an
extrapolation from a list of low-spin states.

The Ward identity is now available for every generator, in particular
for \(P_n-K_n\). Use the radial conjugation already defined in n4:

\[
\delta^\hbar=\Lambda^{(1)}(P_n)-\Lambda^{(1)}(K_n),\qquad
O^{\Theta_I,\hbar}
=e^{-\frac\pi4\delta^\hbar}
\Big[\big(e^{\frac\pi4\delta^\hbar}O\big)^{\Theta_n}\Big].
\]

The finite transformation does not require an infinite-derivative
completion. Classically it is the actual conformal transport of the
finite-jet source. Its one-loop correction is the Duhamel formula

\[
e^{t(\delta^0+\hbar\delta^1)}O
=e^{t\delta^0}O+
\hbar\int_0^t
e^{(t-s)\delta^0}\delta^1e^{s\delta^0}O\,ds
\pmod{\hbar^2}.
\]

At each fixed coupling order the inserted \(\delta^1\) is local with
finite differential order. The source is transported along the
conformal map with support away from its chart singularity, as in the
existing radial definition.

The literal source-algebra certificate independently computes the
Cayley adjoint action on all 62 generators. Its odd block has
\((\operatorname{ad}_{P_n-K_n})^2=-1\), giving
\[
e^{\frac\pi4\operatorname{ad}_{P_n-K_n}}
=\frac{1+\operatorname{ad}_{P_n-K_n}}{\sqrt2}
\quad\text{on the 32 odd generators}.
\]
Its 15-dimensional conformal block obeys
\((\operatorname{ad}_{P_n-K_n})^3=-4\operatorname{ad}_{P_n-K_n}\);
the exact exponential there is
\[
1+\frac12\operatorname{ad}_{P_n-K_n}
+\frac14(\operatorname{ad}_{P_n-K_n})^2.
\]
The 15 internal rotations are fixed. These exact matrices carry the
reflection conjugation into the radial conjugation of n4/definitions.md.
The opposite Cayley sign fails the checked odd-generator identity.

Using reflection covariance, the Ward identity, and this finite
transport gives, for every original generator \(X\),

\[
\boxed{
\big\langle-\Lambda^{(1)}(X)O_1,O_2\big\rangle_{\rm rad}
=\big\langle O_1,-\Lambda^{(1)}(X^\dagger)O_2\big\rangle_{\rm rad}
\pmod{\hbar^2}.
}
\]

The two-point form on the right is still the independently renormalized
graph form. The \(K_1\) term in its radial conjugation is retained. It has
not been assumed to vanish on \(W_0\), or on any other family.

## 5. The one-loop Gram equation and its scope

The bilinear Ward equality in Section 4 holds on the original closed
sources, including exact and null directions, and uses no inverse Gram
matrix. It descends to the physical \(\Lambda^{(0)}\)-cohomology and to
the quotient by the radical of the **full** two-point form: exact
directions decouple, and the Ward identity makes that radical
invariant. For the matrix formulas only, choose a finite physical weight
block on which the tree form is nondegenerate, so
\(\mathrm{Gram}_{\rm tree}^{-1}\) exists. A tree-null direction whose
quantum pairing is nonzero cannot simply be removed; it remains covered
by the bilinear identity, rather than by a formula requiring a
nonexistent inverse. Expanding the equality on a nondegenerate block,
using the notation already defined in n4, gives

\[
S_1\big|_{S^\alpha{}_i}
=-\bigl(Q_1\big|_{Q^i_\alpha}\bigr)^{\rm adj}
+\hbar\Big[
\{S^{(1)}(S^\alpha{}_i),-\},
\mathrm{Gram}_{\rm tree}^{-1}\mathrm{Gram}_1
\Big],
\]
\[
S_1\big|_{\bar S^{\dot\alpha i}}
=+\bigl(Q_1\big|_{\bar Q_{\dot\alpha i}}\bigr)^{\rm adj}
+\hbar\Big[
\{S^{(1)}(\bar S^{\dot\alpha i}),-\},
\mathrm{Gram}_{\rm tree}^{-1}\mathrm{Gram}_1
\Big].
\]

The minus sign in the first line is the repository's stated radial
spinor convention. The full unexpanded equality also covers operators
of different lengths. Their off-diagonal Gram entries must be retained;
one cannot use a diagonal fixed-length truncation to assert adjointness
of a length-changing supercharge.

The dilatation line is self-adjoint for the same graph form. On a space
of fixed classical Weyl weight its classical action is scalar, so the
one-loop Gram commutator drops out and \(D_1=D_1^{\rm adj}\). This gives
the condition needed for the existing radial limit at the origin,
without checking only finitely many twist-two matrices.

The result closes the adjointness implication from a full one-loop
N4 equivariant quantization. It does not establish the existence of that
quantization, supply a numerical table of every one-loop two-point
coefficient, or assert reflection invariance for arbitrary incompatible
finite prescriptions. No additional \(K\) Ward hypothesis, unknown
Gram-matrix solution, or finite-spin extrapolation is used. Until the
existence input above is independently verified, F2 remains at its
existing grade.

## Reproduction

Run from the repository root:

    python stage27/adjoint_reflection.py

The JSON stores all 823 gates and SHA-256 hashes of the exact original
input files. The quantum graph and Ward argument is supplied above,
separately from the finite tensor certificate.
