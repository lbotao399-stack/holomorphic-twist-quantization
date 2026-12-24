# Single-Majorana matter-fermion vector Hessian and the complete chiral-multiplet sum

Continue the [ordinary matter-scalar vector row](matter-scalar-vector-polarization.md) for a massless chiral multiplet at zero rigid ghosts and physical exterior momentum \(p^2>0\). Use the single-Majorana BMHV prescription of [the paper's matter continuation](https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/14c6324fd47eb53421a2ee3a1301967c72af5dd9/article_current/sec3_dr_oneloop.tex), not a Weyl propagator or a separately sterile Dirac partner. The exterior vector vertex is \(\bar\gamma_\mu (t^a P_L-(t^a)^T P_R)\), suppressing its common gauge factor. The generators \(t^a\) are Hermitian and the transpose is in the manuscript's fixed unitary frame. Write
\[
 T^{ab}=\operatorname{tr}(t^a t^b),\qquad
 X^{ab}=\operatorname{tr}(t^a (t^b)^T).
\]
\(X\) is symmetric and uses the BMHV reference pairing; it is not intended as an intrinsic representation invariant independent of that continuation. All one-loop coefficients below strip \(\hbar g^2/(4\pi)^2\).

## Spin/chirality trace before doing the integral

Take one physical unit vector polarization \(e\) at both ends, \(k'=k-p,\ \kappa=k\cdot e,\ \kappa'=k'\cdot e\). The Majorana half in \(-\frac12\operatorname{Tr}\log D_\Psi\) is retained when taking the Hessian. For barred loop numerators, the anticommutation of \(\gamma_5\) with both barred gammas makes only equal chirality choices survive. Each spin trace supplies half of the vector trace, and the two flavor orders are \(\operatorname{tr}(t^a t^b)\) and \(\operatorname{tr}((t^a)^T(t^b)^T)\), both \(T^{ab}\). The parity-odd trace is zero for two equal polarizations (and no parity-odd two-vector form factor can be constructed from the single exterior \(p\)). For two hatted momenta \(\hat k'=\hat k\), the hat gamma commutes with \(\gamma_5\) and the exterior barred gamma anticommutes, so only *opposite* chirality choices survive. Both flavor orders equal \(-X^{ab}\), including the explicit minus of the right generator. The full spin trace before its chiral split is
\(\operatorname{tr}_s(\bar\gamma_e\hat{\not k}\bar\gamma_e\hat{\not k})=-4\hat k^2\).
One hatted momentum integrates to zero. The net numerator multiplying \(g^2/[k^2(k-p)^2]\) in the kinetic Hessian is therefore
\[
 2T^{ab}[2\kappa\kappa'-\bar k\cdot\bar k']
 +2X^{ab}\hat k^2
 =2T^{ab}[2\kappa\kappa'-k\cdot k']+2(T^{ab}+X^{ab})\hat k^2 .
\]
In a real antisymmetric generator frame, \((t^a)^T=-t^a\), the second term disappears as it must for the ordinary adjoint-type Majorana continuation. In a one-dimensional charge frame, \(X=T\); dropping the opposite-chirality trace would give an incorrect evanescent coefficient even in this case.

For the hat term Feynman-combine the denominators and shift by a physical multiple of \(p\), writing \(\Delta=x(1-x)p^2\) and \(d=4-2\eta\). The rotational tensor coefficient for \(\hat k^2\) is \((d-4)/d\) times the radial \(k^2\) integral. An integration by parts replaces the latter by \(d/2\) times the one-denominator integral. Since \(\Gamma(\eta-1)=-1/\eta+O(1)\), the exact finite limit of the hatted integral is \(+\int_0^1 \Delta\,dx=+p^2/6\) after stripping \((4\pi)^{-2}\). The BMHV hat correction to the ordinary four-dimensional vector baseline is therefore \(+(T^{ab}+X^{ab})p^2/3\) on **both** polarizations. It is a regulated local term, not a physical gauge anomaly.

## Heat matching for the ordinary full-vector baseline

In the following baseline formulas strip \(T^{ab}\). With \(e\perp p\) the numerator is \(4\kappa^2-k^2-(k')^2+p^2\). For the first term the heat-minus-DR answer is the negative of the transverse charged-scalar bubble, i.e. \(+p^2[(\gamma_E+\log2)/3+7/36]\) after power subtraction. The two canceled denominators contribute \(-2J\) in heat and zero in DR; the [same original two-profile \(J\)](matter-scalar-vector-polarization.md#longitudinal-projection) gives \(+3p^2/4\) after its power term. The last term is \(p^2\) times the common ordinary bubble and contributes \(-p^2 K\), \(K=\gamma_E+1+\log2\). The resulting transverse finite difference is \(-p^2[2(\gamma_E+\log2)/3+1/18]\).

For \(e\parallel p\) the numerator is \([k^2-(k')^2]^2/p^2-k^2-(k')^2\). The first term has the opposite sign from the longitudinal scalar bubble; the second again gives \(-2J\). Thus the heat result is exactly \(-4M/p^2\) with \(M\) as in the scalar calculation. After the common power term \(-1/(2\varepsilon)\) is subtracted, the longitudinal difference is \(+p^2/3\), with no logarithm. DR is zero for the full-vector longitudinal baseline by scalelessness. The baseline transverse DR pole is \(+(2/3)p^2/\eta\): \(+p^2 I_{11}\) contributes \(+1\) and the \(4\kappa^2\) term contributes \(-1/3\).

## Complete ordinary chiral-multiplet row

The heat calculation has no extra hatted term. Subtracting its BMHV value and adding the complex scalar gives
\[
 \boxed{
 p^2\left(
 \left[-T^{ab}\!\left(\gamma_E+\log2+\tfrac14\right)-\tfrac{T^{ab}+X^{ab}}3\right]\mathsf P_T
 +\left[\tfrac34 T^{ab}-\tfrac{T^{ab}+X^{ab}}3\right]\mathsf P_L
 \right).
 }
\]
Here \(\mathsf P_L=p\otimes p/p^2\) and \(\mathsf P_T=I-\mathsf P_L\). The subtracted common heat power coefficient was \(+T^{ab}/\varepsilon\) (scalar \(+3T^{ab}/(2\varepsilon)\), fermion \(-T^{ab}/(2\varepsilon)\)); the ordinary transverse pole coefficient is \(+T^{ab}p^2/\eta\) (scalar \(1/3\), fermion \(2/3\)). No matter Yukawa, auxiliary, or superpotential vertex can provide both exterior vectors in a primitive one-loop two-point graph at this order and with all matter backgrounds zero. Those interactions do enter other Ward rows. This is not yet the matter-induced finite restoring action or a rigid Ward comparison.
