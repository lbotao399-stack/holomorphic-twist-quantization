# A direct physical Ward identity with no restriction on jet order

[One-loop map](README.md) · [Marked lines](TRIANGLE.md) · [Cartesian test](ward.py)

Take $g=0$, the ordinary heat gauge and the completed inputs $\Psi^I,\bar\phi_J$. Work with the coefficient of $Y_{KJL}\bar W^{IK}(\gamma)\bar W^L(\gamma)$, ordered as in [the table](README.md#1-which-terms-to-add). Keep $p,k$ as the plus derivative symbols acting on the first and second barred factors, respectively. Remove $1/(16\pi^2)$. Prescribe the operator polynomial $J(q)$ on the first slot, with the second slot at $p+k-q$. The **connected** part of a linear map on two inputs is its value on their product minus the two single-input values multiplied by the other tree image with the graded signs. The maps here preserve the unit at tree order. Any one-loop bulk derivation drops out of this comparison.

## 1. Open the ordinary BV cut directly

At this coefficient the two bulk Hessians are the barred Hessian and the $\phi,\phi$ term $Y_{KJL}F^L$ in the unbarred Hessian. On the first edge of the insertion the only available BV pairing is that of $i\sqrt2\bar F^{\ddagger I}$ with $\bar F_I$. Its coefficient is $-i\sqrt2$. The other two edges are the ordinary scalar lines of numerator one. The split gauge has zero scalar line there. The acyclic tree at the outgoing auxiliary supplies $F^L=-\bar W^L/3$. Equivalently the difference can be calculated with $F$ still external and this substitution made last.

For $r_0,x_*$ of [the zeroth face](TRIANGLE.md#3-combine-the-marked-positions-first) one has $x_*=p+v k$. At positive cut time the scalar Gaussian and the two integrations give measure $d^2\alpha/\alpha_0$ on $\Delta_0$. At zero cut time they give the extra $(1-\alpha_0)^{-2}$ on the same region. The two plus momenta have zero covariance. Thus the direct answer is
$$
 \begin{aligned}
 \pi_\infty s_{1,\rm std}^{\rm conn}(J)
 &=\frac{i\sqrt2}{3}\int_0^1dv
       \int_{r_0}^1\frac{r J(r x_*)-r^{-1}J(x_*)}{1-r}\,dr\\
 &=\frac{i\sqrt2}{6}
    \left(\mathcal L_0J+\int_0^1 J(p+v k)\,dv\right).
 \end{aligned}                                                     \tag{1}
$$
The first line uses no gauge homotopy. In particular the coefficient for $J=1$ is $-i\sqrt2\log(3/2)/3$.

## 2. Calculate from the transport in the opposite direction

Write $d$ for the classical differential, with $d\Psi^I=-i\sqrt2\,\bar W^I$ and $d\gamma_J=0$. The connected retained cut at this coefficient vanishes. The two terms in the commutator are
$$
 \begin{aligned}
 \pi_\infty U_1^{\rm conn}d(J)
 &=\frac{i\sqrt2}{6}\int_0^1 J(p+v k)\,dv,\\
 d\,\pi_\infty U_1^{\rm conn}(J)
 &=-\frac{i\sqrt2}{6}\mathcal L_0 J .
 \end{aligned}
$$
For the first term opening $\bar W^I$ gives $\bar W^{IK}$, and the two scalar bubble gives the additional $-1/6$ from `Z`. All derivatives of $\bar W^I$ can hit either the unopened background of momentum $p$ or the selected scalar of momentum $v k$. For the second term the surviving $\Psi^L$ from `DY` is varied. Their difference is (1) for every polynomial $J$. In the undifferentiated case the two constants cancel. This is the sign expected from the forward map $\pi_\infty(1-\hbar U_1)$.

The [test](ward.py) additionally performs Cartesian angular integration of the zero-form cut, separately from the one-form integrals used for the map. It compares twenty polarizations and checks the same-site ordered curl in [the active vector response](README.md#2-elementary-periods).
