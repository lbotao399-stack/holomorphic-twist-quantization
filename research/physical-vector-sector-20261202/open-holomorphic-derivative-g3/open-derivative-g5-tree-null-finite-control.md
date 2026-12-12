# A tree-null color control with a nonzero marked coefficient

At the original off-shell kinematics, take the open colors
`(3,1; 1,1,2,1,1)`, ordered as the two input colors, then the
exterior gluino and four vectors. Direct contraction of the
pure-vector source tree gives zero for both its partial-derivative
and its connection terms. The individual marked word records give
50 nonzero contributions whose exact sum is `1/8` in units of
`g^5/(4 pi)^2`. This rules out a single scalar multiple of that
tree tensor, not general operator redefinitions.

The same color evaluation on the independent ordinary residue bank
gives bare pole zero and explicit hatted finite term `35/96`.
The component is the signed combination of zero-based ordered probe
rows `1 - 3 - 4 - 7 - 12`. The
[color replay](check-open-derivative-g5-tree-null-heldout.py)
rebuilds the pairing basis projection and its inverse; the
[direct tree and word replay](check-open-derivative-g5-tree-null-heldout-direct-tree.py)
checks the tree and unrestricted marked-word values independently
of the compressed marked coefficients.

These are evaluations of fixed-kinematics tensors, not a new
ordinary graph integration at this color. If the complete Ward
matching holds and the finite counterterm contribution vanishes in
the chosen prescription, the independently computed barred ordinary
finite amplitude should be `-23/96`. Neither premise of that
conditional test is inferred from the zero tree. In particular the
barred target is not substituted into the missing ordinary diagrams.
