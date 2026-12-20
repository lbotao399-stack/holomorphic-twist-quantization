# Translating Stage 25 to Paper I

[Stage 25 matrices](../stage25/conventions.py) · [Paper I matrices](../papers/I_dr_axiomatic/sections/s02_axioms.tex#L7-L47) · [Matrix calculation](ghost/check_conversion.py) · [Output](ghost/conversion.log)

The two sources assign opposite signs to the time component of $\sigma^\mu$. Use $r_0=-1$, $r_1=r_2=r_3=1$ on the coordinate and vector components, so the two bispinor vectors agree. The Stage 25 column is $(\lambda_+,\lambda_-,\bar\lambda_{\dot+},\bar\lambda_{\dot-})^{\mathsf T}$. The Paper I lower two entries are $-\bar\lambda^{\dot a}$. With $a=(1-i)/\sqrt2$ the spin change $S$ and the Clifford identities are
$$
\begin{aligned}
 S&=\operatorname{diag}(a\mathbf 1_2,-a^{-1}\varepsilon^{\dot a\dot b}),
 &S^{\mathsf T} C_{\rm I} S&=-i C_{25},\\
 (r_\mu\gamma^\mu_{\rm I}) S&=-i S\gamma^\mu_{25}
       \quad(\text{one component at a time}),
 &\Gamma_{\rm I}^m&=-i\Gamma_{25}^m,\qquad
 (\gamma_5)_{\rm I}S=S(\gamma_5)_{25}.
\end{aligned}
$$
The hatted generators of Stage 25 square to the negative metric. Those of Paper I square to the positive metric. For both bar and hat directions the transformed $C\gamma$ is $-C_{25}\gamma_{25}$. Thus the kinetic terms have opposite action sign as required by the two exponent conventions.

Keep the unit chiral parameter. With the time component understood as above,
$$
 \lambda_{\rm I}=S\Lambda_{25},\qquad
 \xi_{\rm I}=a^{-1}S\Xi_{25},\qquad
 \mathfrak c_{\rm I}=-a^{-1}c_{25},\qquad D_{\rm I}=D_{25}.
$$
In particular $\bar\lambda_{{\rm I},\dot a}=a^{-1}\bar\lambda_{25,\dot a}$. Substitution in the gauge and rigid variations gives
$$
\begin{aligned}
 -i\bar\xi_{\rm I}\gamma_{{\rm I},M}\lambda_{\rm I}
  &=i a^{-1}\Xi_{25}^{\mathsf T} C_{25}\gamma_{25,M}\Lambda_{25},\\
 \tfrac i4[\gamma_{\rm I}^M,\gamma_{\rm I}^N]\xi_{\rm I}
  &=-\tfrac i{4a} S[\gamma_{25}^M,\gamma_{25}^N]\Xi_{25}.
\end{aligned}
$$
Thus on transformed fields the differential is $a^{-1}s_{25}$. The right-antifield term transforms with the negative action sign, so the dual column is $-a S^{-\mathsf T}\Lambda^\ddagger_{25}$. In particular $\lambda_{\rm I}^{\ddagger-}=-\lambda_{25}^{\ddagger-}$. Restoring the invariant metric on adjoint indices,
$$
 \widetilde f_{\rm I}=-2i\mathfrak f_{25},\qquad
 a^{-1}(-2i)(-\Gamma_{25}^m\hat\nabla_m\lambda_{25,+})
 =-2i\Gamma_{\rm I}^m\hat\nabla_m\lambda_{{\rm I},+}.
$$
The last equality uses $i/a=-a$. It agrees with the operator cut in [Paper I §4](../papers/I_dr_axiomatic/sections/s04_origins.tex#L19-L56). The substitution $\bar\lambda_{25,\dot a}=i p_{+\dot a} c_{25}/2$ gives $\bar\lambda_{{\rm I},\dot a}=-i p_{+\dot a}\mathfrak c_{\rm I}/2$.

Strip the structure constants, switching from the Stage 25 bracket to $C^A{}_{BC}$ in Paper I. The two open factors are
$$
 \frac{a^{-1}(-a^{-1})(-2i)^2}{(-a^{-1})^2}=4,\qquad
 \frac{a^{-1}(-2i)^3}{(-a^{-1})(-2i)}=4 .
$$
For a planar segment the Stage 25 trace metric gives $N$ per empty face. With $T_A=-i t_A$ and $2\operatorname{tr}(t_At_B)=\delta_{AB}$ in Paper I,
$$
 \kappa^{AB}(T_A)^i{}_j(T_B)^k{}_l
 =-\tfrac12(\delta^i{}_l\delta^k{}_j-N^{-1}\delta^i{}_j\delta^k{}_l).
$$
The identity term vanishes in the commutators. Hence $4(-N/2)^2=N^2$ as in [the two-loop colour face](../papers/I_dr_axiomatic/sections/s12b_fan.tex#L884-L918). The open factor and the face factors must be converted together.
