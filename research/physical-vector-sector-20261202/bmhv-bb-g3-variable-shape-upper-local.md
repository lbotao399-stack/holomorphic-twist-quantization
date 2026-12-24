# Local pole and explicit evanescent term on the variable BMHV g³ shape

Keep the color-contracted \(bb\) insertion with two rigid ghosts and
nonzero source transfer. The ordered exterior \(SU(2)\) colors are
\((1,2,3)\) for
\(\bar\lambda_{\dot1}(p),\lambda^{\ddagger-}(q),V_1(r)\), with
\(p=(1,0,2,0),q=(0,1,0,1),r=(z,-1,1,2)\).
These are signed source-engine units, before conversion to literal \(bb\).

The local angular/Taylor computation keeps the constant and
\(z\)-dependent parts of the external shifts as independent monomials.
The linear momentum expansion of the propagators is taken before
the ultraviolet angular extraction, and the external Euler and
curvature factors keep their own full \(z\) polynomials. The pole is
the coefficient before explicit hat traces; the once-hatted pole
is multiplied by \(d-4=-2\epsilon\) to give the explicit evanescent
finite term. Both are computed separately for the seven upper
source partners, without using any finite marked amplitude. Only the
partner obtained by varying the vector to the external gluino is
nonzero in these two local columns.

Summing the upper partners on this projection gives
\(-12i/\epsilon\) and an explicit evanescent finite part of \(-i\).
The independently evaluated [lower and bulk parts](bmhv-bb-g3-variable-shape-lower.md)
give \(12i/\epsilon\) and \(8i\); the total ordinary pole therefore
vanishes, while the explicit evanescent finite sum is \(7i\).
All seven pairs agree with the prior independent fixed reduction
at \(z=2\). The vector-antifield to minus-antifield partner was
also replayed at \(z=-1\).

The \(7i\) is **not** the complete finite amplitude. The barred
angular \(O(\epsilon)\) correction multiplying a \(1/\epsilon\) pole
belongs to the barred finite integral, not to this explicit hat sum.
The remaining barred terms must be integrated and added separately.
This is one off-shell polarization under a continuous variation of
the external invariants, not unrestricted kinematics or a complete
one-loop result for \(s_1(bb)\).

In the prepared replay worktree, run:

    OPENBLAS_NUM_THREADS=1 python check-bb-g3-variable-shape-upper-local.py

[Exact receipt](out/bb-g3-variable-shape-upper-local.json).
