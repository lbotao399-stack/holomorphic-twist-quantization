# A commuting-input SU(3) test of the relative holomorphic derivative

This check uses the fixed spin and local momentum projection of the
[open-color result](relative-open-color-polynomial.md). It does not extend
that projection to general momentum or evaluate new loop integrals.

Use the trace pairing on complexified \(\mathfrak{su}(3)\) and take
\(A=\operatorname{diag}(1,-1,0)\), \(B=\operatorname{diag}(0,1,-1)\),
\(C=E_{12}\), \(D=E_{23}\), \(E=E_{31}\), where \(E_{ij}\) is a matrix unit.
The input colors commute, but the exterior colors do not. The exterior fields
are \(\bar\lambda^C_{\dot1}(0),V^D_{+\dot1}(p_1),V^E_{+\dot1}(p_2)\). Put
\(a=(p_1)_{+\dot2}\) and \(b=(p_2)_{+\dot2}\) in the local residue.

The three middle-bracket rows \(S_C,S_D,S_E\) in the open-color result
differ by commutators:
\[
\begin{aligned}
S_C-S_D&=-\langle [E,[C,D]],[A,B]\rangle,\\
S_C-S_E&=-\langle [[E,C],D],[A,B]\rangle .
\end{aligned}
\]
For the first difference, the four nested adjoint actions combine as
\([\operatorname{ad}E,[\operatorname{ad}C,\operatorname{ad}D]]\);
invariance moves the resulting commutator onto the input pair. For the
second, they combine as
\([[\operatorname{ad}E,\operatorname{ad}C],\operatorname{ad}D]\).
The \(a^2,b^2\) coefficients therefore vanish on the whole kernel of
\(\bigwedge^2\mathfrak g\to\mathfrak g,\ A\wedge B\mapsto[A,B]\),
not only on decomposable pairs with commuting inputs. On that kernel the
mixed coefficient is four times the common color row. The mixed coefficient
need not vanish: in the matrix test all three rows are \(3\).

| Marked family | Relative curvature source | Literal relative \(b\) source |
| --- | ---: | ---: |
| Partial derivative | \(3a^2+6ab+3b^2\) | \(-3a^2/4-3ab/2-3b^2/4\) |
| Covariant connection | \(-3a^2+6ab-3b^2\) | \(3a^2/4-3ab/2+3b^2/4\) |
| Sum | \(12ab\) | \(-3ab\) |

All entries are in units \(g^3/(4\pi)^2\), stripping the exterior fields
and chiral ghost. The literal source is
\((\nabla_{+\dot1}b)_A b_B-b_A(\nabla_{+\dot1}b)_B\), with
\(b_A=-\widehat f_A/4\). It is minus one quarter of the curvature source used
for the ring exports. The matrix inputs specify multilinear colors, not
individually normalized generators.

Run **node replay_commuting_input_su3.js**. This verifies both commutator
identities and the split momentum polynomial on all \(8^5\) basis
assignments. It also directly re-contracts the two unchanged marked-ring
exports with the inverse trace metric, separately for the partial and
connection families, at the displayed matrix colors. The square
cancellation is a cancellation *between* those families. This is an
algebraic replay of the exported loop coefficients, not an independent
regulator or source-partner subtraction. A proposal that depends on the
input pair only through \([A,B]\) cannot account for this nonzero marked
component. This check does not forbid independent finite operator
redefinitions outside the fixed prescription.
