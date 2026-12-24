# Nonzero local Ward residual for the current \(g^2\) \(bb\) subtotal

> **Superseded calculation.** The mixing sign was reversed when ordering the antighost, and the ordinary rigid-curvature antifield triangle was missing. The [corrected calculation and restored local check](bmhv-bb-xi2-curvature-terminal.md) replace this historical subtotal.

This is a consistency check, not a new diagram amplitude or a claim
that the full renormalized differential fails. Use the pure-SYM
shifted Feynman-gauge BMHV prescription of the manuscript at
\(d=4-2\epsilon\). Set
\[
 K=\frac{g^2C_{\rm adj}}{(4\pi)^2},\qquad
 \theta=\lambda^{\ddagger-},\qquad \psi^{\dot a}=\bar\lambda^{\dot a},
 \qquad E=\partial_{+\dot a}\psi^{\dot a}.
\]
A repeated colour index in a quadratic expression is paired by
the invariant metric. \(t\) grades powers of the commuting
chiral rigid ghost \(\xi=t\xi_0\). We work at order \(g^2\)
and in the part of the Ward test with two physical
\(\psi\)'s, no other fields, and only \(\partial_+\) derivatives.
We do **not** take zero source momentum or quotient by total
derivatives.

## Direct test on the linear differential

At the required linearized order write \(s_0=s_{\rm BV}+tQ\)
in this projection. The relevant variations are
\(QV_{+\dot a}=-2\psi_{\dot a}\), \(Qf_{++}=-2E\),
\(Q\psi=0\), and \(s_{\rm BV}\theta=-iE\).
The linear antighost differential produces the gauge-fixing
multiplier (or \(-\partial\cdot V+c'^\ddagger\)
after elimination), not a physical gaugino. Free \(V^\ddagger\)
and \(D^\ddagger\) variations yield bosons, and the opposite
gaugino antifield components yield either chiral gauginos
or a \(\partial_-\) derivative. \(Q D\) could in principle
feed this check from a \(t^1 D\psi\) row, but there is no
such row in the bare sum: \(D\) is a decoupled Gaussian at
zero antifields and zero rigid ghost, with no leg on \(O_b\),
\(H_f\), or the cubic \(t^1\) Fierz defect. At \(g^2\) no
nonlinear \(s_0\) term acts on a lower-coupling singlet
one-exterior-leg amplitude: the one-point adjoint invariant
vanishes for a simple gauge algebra, and the free coincident
tadpoles are scaleless.

From [the Stage 36 field contraction](bmhv-bb-stage36-exact.md),
\([t]s_1(O_b)|_{V,\psi}
=K(4T_1+\frac43T_2-\frac23T_3)/16\), at \(g^2\), where
\(T_1=(\partial_{+\dot a}f_{++})\psi^{\dot a}\),
\(T_2=f_{++}E\), and \(T_3=V_{+\dot a}\partial_+^{\dot a}E\).
Let \(D_\psi=(\partial_{+\dot a}E)\psi^{\dot a}\).
Then \(QT_1=-2D_\psi\), \(QT_2=-2 E^A E_A=0\), and
\[
 QT_3=-2\psi_{\dot a}\partial_+^{\dot a}E
       =+2\psi^{\dot a}\partial_{+\dot a}E
       =-2D_\psi .
\]
The two signs in this last step are dotted-index raising
and fermion exchange, respectively. Thus the field graph
sum supplies \(-5K D_\psi/12\) to \([t^2]s_0s_1(O_b)\).

Define the two parts of the off-shell antifield row by
\(A=(\partial_{+\dot a}\theta)\psi^{\dot a}\), \(B=\theta E\).
Then \(s_{\rm BV}(iA)=D_\psi\), but
\(s_{\rm BV}(iB)=E^A E_A=0\). Local closure with the stated
field row therefore requires the coefficient of \(iKA\)
to be **\(5/12\)**. This check does not determine the
coefficient of \(iKB\).

## Comparison with the graphs already computed

The [bare primitive subtotal](bmhv-bb-xi2-mixing.md) is
\(-iK(A+8B)/12\). It has \(A\) coefficient \(-1/12\), hence
its combination with the Stage 36 field row leaves
\[
 [t^2]s_0s_1(O_b)\big|_{\psi\psi;\ \partial_+}=
 -\frac{K}{2}D_\psi
\]
**for these pieces**. This is nonzero on independent odd
jets: set \(\psi^{\dot1}=u\),
\(\partial_{+\dot1}^2\psi^{\dot1}=v\), and the other jets
in \(D_\psi\) to zero; then \(D_\psi=vu\).
The [exterior-jet replay](replay-bmhv-bb-xi2-ward.js)
checks that witness including the dotted-index signs.

For comparison, expanding the Stage 36 class plus its displayed
primitive gives \(iK(5A-2B)/12\) in this projection:
\(iKA/2\) from the \(2it\theta\) in the class and
\(iK(-A/12-B/6)\) from \(tQ\) of the primitive. The difference
(bare minus candidate) is
\(-iK(A+B)/2=-iK\partial_{+\dot a}(\theta\psi^{\dot a})/2\);
at zero insertion transfer it is invisible. Its Ward variation
is also a total derivative but is not the zero *local* operator.
The comparison does not prove that the candidate is the
renormalized \(t^2\) coefficient or fix the missing \(B\) term.

## Implications for a renormalization audit

The article's particular finite bulk restorers \(S_V\) and
\(\int((\gamma_5\xi)\lambda^\ddagger)^2\) have zero **direct**
antibracket with \(O_b(t)\): the former and the latter
depend only on variables in the same commuting BV polarization
as \(O_b\) (\(V,\lambda^\ddagger\), with no conjugate on either
side). A finite four-dimensional input redefinition alone
adds \(s_0 O_1\) and has identically zero further \(s_0\)
variation, so it cannot remove this projected residual while
holding the computed field row fixed. Those facts do not
validate the separate bulk-bridge and singular/evanescent
source cancellations assumed in reducing the full sourced Ward
identity to a bridgeless formula. Check them at nonzero source
transfer, and independently recompute the bare completeness and
signs. Until that reconciliation, neither equate the subtotal
with the full renormalized row nor infer the off-shell \(g^3\)
channel by covariantizing it.
