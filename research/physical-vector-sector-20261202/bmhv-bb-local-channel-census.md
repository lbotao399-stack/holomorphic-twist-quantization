# Local channel census on the chiral rigid-ghost ray

This is a kinematic upper bound on possible primitive local terms,
not a statement that every listed term exists, is independent, or
has been computed. Work with the pure simple-gauge SYM action at
[the current pinned main convention](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/3dbdd6e35494fb3d5fc5061ffeca2ffb8d4c8f4a/article_current/sec2_primer.tex),
\(a=a^\ddagger=0\), and \(\xi=t\xi_0\). Only physical exterior
momenta and projected exterior fields are retained.

The input \(O_b\) has dimension 4, ghost number 0, and left/right
Cartan weights \((2,0)\). The rigid coordinate \(t\) has
dimension \(-1/2\), ghost number 1, and weights \((1/2,0)\) in
the convention of \(\bar f_{++}+2it\lambda^{\ddagger-}\).
The coefficient of \(t^r\) therefore has dimension \(4+r/2\),
ordinary ghost number \(1-r\), odd Grassmann parity, and
Cartan weights \((2-r/2,0)\). The physical right spin is a
singlet; imposing only right Cartan weight zero is a necessary
but not always sufficient test. Hat gamma matrices commute with
physical rotation generators. No axial charge selection is used.

The ordinary slots, with dimensions in parentheses, are variables
\(V(1), \lambda(3/2),D(2),c(0)\); antifields
\(W(3),\lambda^\ddagger(5/2),D^\ddagger(2),c^\ddagger(4)\);
and \(\partial(1)\). A gauge ghost \(c\) has ghost number \(+1\);
antifields have ghost number \(-1\) except \(c^\ddagger\) at \(-2\).
The shifted vector antifield \(W=V^\ddagger+\partial c'\)
represents the exterior antighost by substitution in \(W\);
there is no independent exterior \(c'\) interaction at \(a=0\).
The \(c'^\ddagger\)-dependent action is
\((c'^\ddagger)^2/2-(\partial\cdot V)c'^\ddagger\), up to the
omitted translation-ghost term; it supplies no primitive loop
vertex. All fields of negative ghost number cost dimension at
least two per unit of negative charge. For \(r\ge5\),
\(2(r-1)>4+r/2\), excluding all higher rigid rows.

The table groups all surviving Cartan candidates by field content.
The symbol \(\lambda\) includes both physical chiralities;
\(\partial^k\) is a total derivative count distributed over the
slots, not a total derivative to be dropped. The adjoint single-leg
candidates are displayed for reproducibility but vanish by color.
Each primitive term with \(E\) exterior field or antifield slots
carries \(g^E\): for an action or bulk-defect vertex the power is
its elementary valence minus two, likewise for this insertion;
the sum of valences on a one-cycle graph is \(2I+E\) with
\(I\) the number of vertices. Derivatives and the rigid ghost are
not slots in this counting.

| Rigid degree | Necessary candidate field content prior to color and index symmetries |
|---|---|
| 0 | \(cV^n\partial^{4-n}\), \(0\le n\le4\) |
| 1 | \(\lambda V^n\partial^{3-n}\), \(0\le n\le3\); \(\lambda^3\); \(c\lambda^\ddagger V^n\partial^{2-n}\), \(0\le n\le2\) |
| 2 | \(D^\ddagger\lambda^2\); \(\lambda^\ddagger\lambda\,\partial\), \(\lambda^\ddagger\lambda V\); \(c(\lambda^\ddagger)^2\) |
| 3 | \((D^\ddagger)^2\lambda\); \(D^\ddagger\lambda^\ddagger\partial\), \(D^\ddagger\lambda^\ddagger V\); \(W\lambda^\ddagger\); \(c^\ddagger\lambda\) |
| 4 | \((D^\ddagger)^3\); \(c^\ddagger D^\ddagger\) |

In particular the proposed degree-two \(c^\ddagger c\partial\)
and \(c^\ddagger c V\) local terms are excluded: one derivative or
one vector is a right doublet, while both ghost slots are scalars.
The same right-spin filter eliminates the all-vector degree-two
candidates once their required derivative degrees are included.
This is consistent with, but does not replace, the earlier
integrand-level results. At degree two, \(D^\ddagger\lambda^2\)
selects only \(\lambda_+\lambda_+\). The
\(\lambda^\ddagger\lambda(\partial,V)\) row has two chirality
possibilities, not just the previously computed
\(\lambda^{\ddagger-}\bar\lambda\) row: left antifield with right
field, and right antifield with left field. In each case the left
spinor and left vector weights must both be \(+1/2\).

The [finite replay](replay-bmhv-bb-dagger.py) enumerates doubled
Cartan weights, dimension, ghost number, and parity. It is an
exact integer check, not a Lean or renormalization proof.
