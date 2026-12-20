# The BV pairing from the physical action

[Local map](PARENT.md) · [Direct Hessian calculation](null.py) · [Output](null.log) · [Quantum comparison](QUANTUM.md)

## 1. Possible local forms

Pull the physical BV form back along the intertwiner from [PARENT §3](PARENT.md#3-constructing-the-map-in-either-direction). Factor $M_{\rm Pl}^2$ from the classical action and its symplectic form by expressing the physical duals in units of $M_{\rm Pl}^2$ in the intermediate calculation. Restore it on both at the end. The dimension of a dual in this bookkeeping is two minus that of its field. The differential and all elementary projections then contain no Planck mass.

The three preserved gradings of the bottom fields follow from [JETS §3](JETS.md#3-every-nonlinear-coefficient) and the divergence and curl equations. Denote doubled undotted spin by $2J_L$.

| bottom | ghost number minus R | dimension plus R/2 | $2J_L$ minus R |
|---|---|---|---|
| $c$ | 1 | $-1$ | $-1$ |
| $h$ | 0 | 0 | 0 |
| $b$ | 0 | 1 | 3 |
| $n$ | 1 | 0 | 2 |

A coefficient of antiholomorphic form degree $p$ adds $(-p,p,-p)$. A plus derivative adds $(0,1,1)$ and a minus derivative adds $(0,1,-1)$. The BV pairing has density weights $(-1,2,0)$. In a monomial count both slots being varied among the factors, write $N$ with a subscript for a field count, $j$ for the total component form degree and $d_\pm$ for derivative counts. Then
$$
 j=N_c+N_n+1,\qquad N_b+N_n+d_++d_-=1,\qquad
 2N_c=3N_b+N_n-1+d_+-d_- .
$$
The only possibilities, with unrestricted $h$, are
$$
 (N_c,N_b,N_n,d_+,d_-,j)=
 (0,0,0,1,0,1),\ (0,0,1,0,0,2),\ (1,1,0,0,0,2).
$$
The pullback is closed and invariant under the field differential. The part without a dual and the part linear in duals are separately invariant because that differential preserves the dual count.

The first row would pair variations of $h$ alone. Test its invariance on a variation of $c$ and one of $h$. It would have to vanish when its first slot is
$$
 \partial_{\dot\alpha}\delta c^{\dot\alpha}
       +\delta c^{\dot\alpha}\partial_{\dot\alpha}h
 =e^{-h}\partial_{\dot\alpha}(e^h\delta c^{\dot\alpha}).
$$
This has arbitrary local jets in every form degree. More explicitly, integrate by parts to put the first variation on the left with no derivatives. The resulting differential operator composed on the right with the displayed operator vanishes by the test with arbitrary second variation. Its leading symbol times the independent first momentum component vanishes, forcing the leading symbol to vanish. Descend in order. Hence the first row is zero.

## 2. Rigidity of the two remaining rows

Contract the dual-linear part with the vector field counting $b,n$. By the field-space Cartan identity the resulting one-form is its primitive, and it is invariant because the count commutes with the differential. It evaluates only on base variations $\delta c,\delta h$ and is algebraic in the components. Its part linear in an arbitrary dual defines an endomorphism of the base variations by the canonical pairing of $c,h$ with $b,-n$, respectively.

Here is why this is a superfield endomorphism. The terms with one antiholomorphic derivative in the invariance equation come only from $\bar\partial$. Polarize the algebraic coefficient in all its slots. In Fourier variables the antiholomorphic momenta are independent modulo their sum. The coefficients of each independent momentum are the differences of inserting its exterior generator in any slot and inserting it in the last one, with the exterior permutation sign. Hence an exterior generator can move from any slot to any other. The functional factors through exterior multiplication, followed by extraction of the degree-two component. This argument includes the dual and tangent slots. The remaining dotted contractions are fixed by the single vector and its dual. Thus the map on even test variations must have the form
$$
 (\delta c^{\dot\alpha},\delta h)\longmapsto
 \big(A(h)\delta c^{\dot\alpha}+B(h)c^{\dot\alpha}\delta h,\ D(h)\delta h\big).
$$
No derivative can occur in these two rows. Invariance means the map commutes with the linearized base equations, since the dual equations in [PARENT §1](PARENT.md#1-explicit-holomorphic-theory) are their cotangent lift. In the scalar equation compare the coefficient of $\partial_{\dot\alpha}\delta c^{\dot\alpha}$, obtaining $D=A$. Compare $c^{\dot\alpha}\partial_{\dot\alpha}\delta h$, obtaining $D=D+B$. With $B=0$, the coefficient of $(\partial_{\dot\alpha}c^{\dot\alpha})\delta h$ gives $D'=0$. This leaves precisely one constant.

The Hamiltonian is then fixed by its vector field, up to a vacuum constant. In (2.12) order the candidate with constant one, before multiplying by $M_{\rm Pl}^2$, is
$$
 \int d^4x\,\left[
 -\big(c^{\dot\beta}\partial_{\dot\beta}c^{\dot\alpha}
            -\bar\partial c^{\dot\alpha}\big)b_{\dot\alpha}
 +\big(c^{\dot\beta}\partial_{\dot\beta}h
            +\partial_{\dot\beta}c^{\dot\beta}-\bar\partial h\big)n
 \right]_{\bar1\bar2}.
$$
The square brackets select the ordered two-form coefficient dual to $D_{-\dot1},D_{-\dot2}$. The measure is the original $d^4x$. For example varying $+\partial_{\dot\beta}c^{\dot\beta}n$ on the right gives $+\partial_{\dot\alpha}n$ in $sb_{\dot\alpha}$. The relative sign of $n$ is thus fixed by the curvature calculation.

## 3. Determining the constant by two physical modes

Use derivative symbols $p_{+\dot1}=k$, $p_{-\dot2}=\ell$ with other entries zero, so $p^2=k\ell$. Here $k\ne0$. Take a vierbein fluctuation with the single component $\delta e_{+\dot2}{}^{-\dot1}=1$ at $-p$, and another with $\delta e_{-\dot1}{}^{+\dot2}=1$ at $p$. Vector-to-spinor conversion of the input uses $\sigma^\mu_{\alpha\dot\alpha}$ and that of the output $\bar\sigma_a^{\dot\beta\beta}/2$. In the Cartesian frame the two fluctuations have only the spatial $1,2$ blocks
$$
 \tfrac12\begin{pmatrix}1&i\\i&-1\end{pmatrix},\qquad
 \tfrac12\begin{pmatrix}1&-i\\-i&-1\end{pmatrix}.
$$
They are symmetric after lowering, traceless and transverse for every $k,\ell$. At $\ell=0$ they solve the free Einstein equations. On both the spin connection contracted with $q$ vanishes there by (B.2). Thus they also solve the **shifted** linear equations with all other fluctuations zero.

For clarity the complete Hessian calculation is as follows. For a vierbein variation $f_\mu{}^a$ at momentum $p$, lower the last slot with the background metric to get $f_{\mu\nu}$. Write
$$
 w_{\mu\nu\rho}=(p_\mu f_{\nu\rho}-p_\nu f_{\mu\rho})/2,\qquad
 \omega_\mu{}^{ab}=\eta^{a\nu}\eta^{b\rho}
   (w_{\mu\nu\rho}-w_{\nu\rho\mu}+w_{\rho\mu\nu}).
$$
Here the flat frame identifies world and tangent slots. For the variation $u$ at $-p$ write $\omega(u)$ with the opposite derivative. Put $F_{\mu\nu}{}^{ab}(f)=p_\mu\omega_\nu{}^{ab}(f)-p_\nu\omega_\mu{}^{ab}(f)$. The order with $u$ on the first connection or the inverse frames of $e R/2$ is
$$
 \tfrac12\left[
 (\omega_\mu(u)\eta\omega_\nu(f)-\omega_\nu(f)\eta\omega_\mu(u))^{\nu\mu}
 -u_\rho{}^\mu F_{\mu\nu}{}^{\nu\rho}(f)
 -u_\rho{}^\nu F_{\mu\nu}{}^{\rho\mu}(f)\right]
 =-k\ell/2 .
$$
The reversed placement also gives $-k\ell/2$. The determinant variation is zero by tracelessness. The term with the derivative of the second-order spin connection integrates to zero. This gives $-k\ell$ in the physical Hessian.

It suffices to compare the coefficient linear in $\ell$ on the two null representatives. Differentiating a representative adds a Hessian entry with one null argument, which vanishes at zero. Adding a linear differential boundary to a representative also has no effect on the slope between cycles. Indeed for the momentum-dependent linear differential $s(p)$, differentiation of $s(p)^2=0$ gives $s' s=-s s'$, so $s'$ induces a map on cohomology. The quadratic form is the BV pairing against that map.

The first polarization has $b_{\dot2}(-p)=k$ at $\ell=0$. Directly, (B.2) gives $\omega_{+\dot2,+}{}^-(-p)=k$, so the projected curvature is $-k^2$ and the holomorphic curl fixes the transverse component. The second has $c^{\dot2}_{\bar1}(p)=1$. The latter coefficient also follows from the unshifted ghost $c^{\dot2}$ and $s e_{-\dot1}{}^{+\dot2}=\partial_{-\dot1}c^{\dot2}+\cdots$. There is no Lorentz term in this entry because both spinor slots would have to change. The supersymmetry term vanishes there by $q^+=0$. It is the sole physical component with these gradings and dotted polarization. At the null momentum the longitudinal $b$ is a gauge variation, and the divergence complex removes the longitudinal $c$ and the volume variable. No other entries contribute to the transverse pairing. Now
$$
 [(\bar\partial c^{\dot2}) b_{\dot2}]_{\bar1\bar2}
 =-\ell k .
$$
The constant is **one**. The full holomorphic Hamiltonian and symplectic form of §2 carry exactly $M_{\rm Pl}^2$. The [script](null.py) checks the four-dimensional tensors, the two placements and the plus and minus symbols.

## 4. Local symplectic splitting

The physical intertwiner has nondegenerate pullback by §§1–3. Its linear image therefore has a polynomial symplectic projector obtained from the transpose and the inverse **algebraic** pulled-back form. Its orthogonal complement is acyclic with polynomial contracting homotopy by [PARENT §3](PARENT.md#3-constructing-the-map-in-either-direction). Here are details ensuring local splittings in this assertion.

At zero momentum take a homogeneous basis of the complement. Lift it using the projector onto the complement. Together with the linear inclusion these columns form a polynomial basis. Indeed, after the constant invertible part each positive-derivative term is strictly triangular in dimension plus R/2 among the finitely many field components. Apply the same argument to reduce the complement pairing to its constant part, using the finite binomial series for the inverse square root of its relative matrix. The matrix is self-adjoint for the constant pairing. At zero momentum reverse the complementary differential pairs. If $h$ is the reversal, $s h+h s$ on the complement is now identity plus strictly triangular derivative terms. Compose $h$ with its polynomial inverse to get the contraction, since $s$ commutes with the anticommutator.

Extend the nonlinear map off the image by these linear complement columns. The difference from the product symplectic form is closed and restricts to zero on the image. Contract with radial scaling of the complement and integrate from zero to one. This gives a primitive vanishing there. The relative Moser equation, contracting the vector field with the interpolated two-form to give minus this primitive, has a local solution by recursion in fluctuation order. The vector field fixes the image. The Hamiltonian on the image is the one just computed. All remaining nonquadratic terms contain complement factors. At lowest remaining order their variation under the linear differential vanishes by the master equation. Reverse complement pairs and divide by their count, also on derivatives. This commutes with integration by parts. The primitive generates a canonical flow eliminating that order. Induction gives a local canonical equivalence with the holomorphic theory plus a free acyclic summand. No infinite collection of parent fields has been put in a quantum loop.
