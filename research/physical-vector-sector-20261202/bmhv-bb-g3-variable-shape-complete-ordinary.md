# Complete ordinary BMHV g³ Ward comparison on a variable momentum shape

This result concerns the color-contracted \(bb\) insertion of pure
Majorana \(\mathcal N=1\) SYM with two rigid supersymmetry ghosts.
Take ordered \(SU(2)\) exterior colors \((1,2,3)\) for
\(\bar\lambda_{\dot1}(p),\lambda^{\ddagger-}(q),V_1(r)\), with
\[
 p=(1,0,2,0),\qquad q=(0,1,0,1),\qquad r=(z,-1,1,2).
\]
The transfer into the insertion is \(-p-q-r\).
The three-momentum Gram determinant is \(8z^2-8z+47>0\).
Thus this is a genuine change of invariants, not a rotation or
rescaling of one previously integrated point.

The seven upper source partners are separately contracted and
integrated with \(z\) retained in the numerators and denominator
shifts. The barred angular average is performed through
\(O(\epsilon)\) in \(d=4-2\epsilon\). The shifted inverse-route
polynomials carry a common Gram denominator; this avoids repeated
rational-function reductions during multiplication. Scalar raised
integrals are lowered using the \(d\)-dimensional integration-by-parts
recurrence with poles and finite pieces carried separately. For one
raised line the recurrence may pinch other routes; these contributions
are not dropped. The explicit hat calculation is a separate
ultraviolet Taylor calculation. Both ordinary pole calculations agree
symbolically in each upper partner. The independently stored full
fixed-kinematics Ward result at \(z=2\) agrees for every upper partner.
The earlier targeted box and two triangle replays are also checked
against the new upper residues before assembly.

Assemble with the separately calculated
[lower](bmhv-bb-g3-variable-shape-lower.md),
[fixed-loop bulk](bmhv-bb-g3-variable-shape-fixed-bulk.md), and
[moving cubic bulk](bmhv-bb-g3-variable-shape-moving-bulk.md)
contributions. Every independent scalar integral and logarithm
cancels. The barred finite residue is \(-2i\) and the explicit
evanescent finite term is \(+7i\) in signed source-engine units.
The pole vanishes. With the physical minus-antifield sign and the
literal \(bb\) normalization included, the result is
\[
        \frac{5i}{4}\frac{t^2g^3}{(4\pi)^2},
\]
where \(t\) is the commuting rigid ghost. This agrees with the
independent marked result only after the ordinary calculation
and Ward assembly. The marked result fixes no ordinary graph.
The audit compares 15 box entries and 14 triangle entries between
the two symbolic reductions. The final cancellation is separate
in three box channels, six triangle channels, seven external-scale
logarithms and the subtraction-scale logarithm.

The result is restricted to **one exterior polarization and this one
continuous family of momenta**. It is not an unrestricted ordinary
Ward tensor, an open-source-color result, or the complete \(s_1(bb)\).

In the prepared replay worktree, with the earlier bulk/lower receipts:

    OPENBLAS_NUM_THREADS=1 python check-bb-g3-variable-shape-upper-full.py --parallel 6
    python audit-bb-g3-variable-shape-full-masters.py
    python check-bb-g3-variable-shape-assemble.py

[Separate upper rows](out/bb-g3-variable-shape-upper-full.json) ·
[Assembled receipt](out/bb-g3-variable-shape-complete-ordinary.json).
