# Quartic field row: the unique local Bose-symmetric color–spin tensor

Work in the Majorana BMHV prescription for the contracted
\[
 \sum_A b_A b_A,\qquad b_A=-\tfrac14(\bar f_{++,A}+2it\lambda_A^{\ddagger-}).
\]
The one-rigid-ghost four-field component has one dotted gluino and
three vectors. After stripping \(t g^4/(4\pi)^2\), a local coefficient
has degree zero in exterior momenta. Since its required left weight
is \(3/2\), all three vectors are in the highest-weight left component;
their right indices are still free. There is no restriction on the
external adjoint colors.

## Bose symmetry fixes the local tensor up to one scalar

Write \(x_0\) for the dotted gluino doublet and \(x_1,x_2,x_3\)
for the three highest-left-weight vector doublets. Set
\([ij]=x_i^0x_j^1-x_i^1x_j^0\). The three dotted singlets
\[
 L_1=[01][23],\quad L_2=[02][31],\quad L_3=[03][12]
\]
span a two-dimensional space since \(L_1+L_2+L_3=0\).
This follows directly by contracting the four doublets in pairs;
alternatively the singlet multiplicity is two from the product of
four doublet characters. Under permutation \(\sigma\) of the three
vectors, \(L_i\mapsto\mathrm{sgn}(\sigma)L_{\sigma(i)}\).

For the color factor let \(T_i\) be the trace of the four adjoint
actions, with vector \(i\) opposite the gluino in the cyclic word.
Reversal and cyclicity make this unambiguous. Indeed there are three
words: with exterior colors ordered \(C,D,E,G\), their order in the
Wick replay is \(T_2,T_3,T_1\). Every connected one-loop adjoint color
graph reduces to these traces: open up quartic vertices, remove
paired metric edges, peel the trees off the unique cycle as iterated
commutators, and expand the commutators inside the trace.
The \(T_i\) permute without a sign. The space of candidate terms has
dimension six before the joint Bose constraints. The exact permutation
matrix has rank five, so the unique joint invariant is
\[
 T_1(L_2-L_3)+T_2(L_3-L_1)+T_3(L_1-L_2).
\]
This argument does not discard external polarizations or fit a trace
tensor from one \(SU(2)\) number. It uses neither a field equation
nor any cohomological replacement of the off-shell field component.

## Coefficient from the independent marked diagrams

Re-reduce the full, independent marked residue to adjoint trace
words **before** setting any color or polarizations. The 42 connected
color keys are additionally compared with direct integer adjoint
contractions on all 81 \(SU(2)\) four-color assignments, separately
for every key. The simultaneous Bose null space is computed
independently of this diagram sum. In the literal \(bb\)
normalization, the three cycle-length families multiply the
same invariant above:

| Cycle length | Marked contribution |
|---|---:|
| Three | \(-3/4\) |
| Four | \(29/48\) |
| Five | \(-11/48\) |
| Total | \(-3/8\) |

The aggregate reproduces the Cartesian projections
\(3/2,-3/4,-3/4\) for the color rows \((1,1,2,2),(1,2,1,2),(1,2,2,1)\);
the comparison retains the fixed physical polarization dictionary.
This is an exact universal expression for the **marked local
field tensor**, independent of exterior momentum, not a claim
that the ordinary Ward graphs have been shown to localize at
general kinematics, or that the BV completion is determined by
this field tensor alone. If ordinary locality is established
independently, any single nonzero projection suffices to fix its
local scalar coefficient.

## Replay

Regenerate the pinned independent marked graph receipt with the
[parameter-first replay](bmhv-bb-g4-hat-clifford-audit.md), or use
its exact archived result with canonical JSON SHA-256
`6cf9c2869e7834ad866b7ffe524bcea2e516d10606b9a37652dd46658e237c0c`.
Place it at `out/bb-g4-independent-hat.json` beside the
materialized scripts. Then run:

```sh
OPENBLAS_NUM_THREADS=1 python assemble-bb-g4-ordinary-field-trace-probe.py --project-marked
OPENBLAS_NUM_THREADS=1 python audit-bb-g4-field-bose-trace-tensor.py
```

[Exact tensor receipt](out/bb-g4-field-bose-trace-tensor.json).
