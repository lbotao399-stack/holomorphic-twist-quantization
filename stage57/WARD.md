# Recovering the finite terms from two BRST identities

[Component table](ward.log) · [Longitudinal extraction](ward.py) · [Independent source attachments](controls.py) · [Combination](README.md)

## 1. Local coefficient

[cycle.py](cycle.py) takes all labelled cycles, keeping the momenta at the insertion independent. All other vertices impose momentum conservation. Use the incoming momentum at the earlier Wick slot of each propagator and multiply by the parity of the permutation of odd slots. The two orientations of a marked cycle carry the common factor $1/2$. With the [Stage 25 Clifford rule](../stage25/bmhv.py#L49-L104), keep the coefficient of $\hat g^m{}_m$ before putting $\hat g^m{}_m=-2\varepsilon$. Primitive entries use the [Stage 52 radical decomposition](../stage52/vertices.py).

The external degree needed here is at most one. The shifted denominator gives
$$
 (k+q)^{-2}\big|_{0,1}=(k^2)^{-1}-2k\cdot q\,(k^2)^{-2}.
$$
For $n$ denominator powers, $r$ hatted momentum factors and physical Cartesian exponents $k_i$, the logarithmic condition is
$$
 r+\sum_{\substack{1\le i\le4\\\text{Cartesian exponents}}}k_i=2n-4 .
$$
A monomial with an odd Cartesian exponent vanishes. For even exponents and even $r$, the four-dimensional residue per hatted pairing is
$$
 \frac{\prod_{i=1}^4(k_i-1)!!}{\prod_{j=0}^{n-3}(4+2j)} .
$$
This follows by pairing the centered Gaussian and taking the common radial logarithm. The $r$ hat factors are paired together with the Clifford labels before taking their traces. Terms are kept in orders zero and one of the hat dimension. A common analytic radial factor multiplying a nonzero physical pole is scheme dependent. It cancels in differences with equal residues and in the summed Ward breaking where the pole is zero. Only the contribution $-2R_1$ of the hat trace to the finite part is used below. Ordinary nonlocal loop amplitudes are not identified with this local coefficient.

## 2. Bulk restoration

Use external $\lambda^B,\bar\lambda^D,V^E$ or $c^E$ in that order, and momenta $p_0,p_1$ on the gauginos. Suppress the common $(C_4\gamma^\mu)_{\alpha\dot\alpha}$, $1/(16\pi^2)$ and the coupling at the indicated order. The [Yukawa vertices](../stage26/chiral/cmodel.py#L118-L128) are `Y1_P` and `Y2_P`. Insert the chiral fermion vertex `Pg_P` or the scalar vertex `sg_P` in both orders relative to the second Yukawa vertex. For the gauge identity use the three-field defect from [Stage 56](../stage56/defect.py).

| Matter loop | Pole residue | $-2R_1$ |
|---|---|---|
| $g^2$, two Yukawas | $-ip_{1,\mu}\operatorname{tr}(\rho_B\rho_D)$ | $0$ |
| $g^3$, scalar vertex | $\operatorname{tr}(\rho_B\rho_D\rho_E)$ | $0$ |
| $g^3$, fermion vertex | $-\operatorname{tr}(\rho_B\rho_E\rho_D)$ | $-\operatorname{tr}(\rho_B\rho_E^T\rho_D)$ |
| $g^3$, $\Delta_{\rm BRST}$ | $0$ | $i(p_0+p_1)_\mu\operatorname{tr}\big(\rho_B(\rho_E^T+\rho_E)\rho_D\big)$ |

The pole completes the derivative by $[\rho_D,\rho_E]$. The ghost momentum is $p_c=-p_0-p_1$. The linear BRST transformation $s_{\rm BRST} V_\mu=i p_{c,\mu}c$ gives a **plus** sign after the even gaugino bilinear. Inverting it on the negative of the last entry gives the positive bulk counterterm
$$
 N_{BDE}=\operatorname{tr}_{\mathcal R}
       \big(\rho_B(\rho_E^T+\rho_E)\rho_D\big)
$$
in these units, with the gaugino component now fixed by $K_S=1$. This vanishes in an orthogonal representation frame. The opposite ordering of the external fermions is also tested with its exchange sign.

## 3. Counterterm for the varied source

Put the insertion $s_0\mathcal O$ at the root, labelled `J` in [interactions.py](interactions.py). The remaining Yukawa is `Y2_P`. The derivative of the symmetric product of scalars is
$$
 \frac{\partial(\bar\phi_I\bar\phi_J)}{\partial\bar\phi_C}
 =\delta^C_I\bar\phi_J+\delta^C_J\bar\phi_I .
$$
The first choice leaves the trace, with $\delta^C_A$, and the second opens that trace between $C$ and $A$. Hence on each line of the preceding table replace
$$
 \operatorname{tr}(\rho_B\,\cdots\,\rho_D)
 \quad\longmapsto\quad
 \delta^C_A\operatorname{tr}(\rho_B\,\cdots\,\rho_D)
          +(\rho_B\,\cdots\,\rho_D)^C{}_A .
$$
For the pole with the scalar vertex use the order $B,D,E$ displayed in the table. The scalar at the insertion carries independent momentum. The ghost in the gauge-defect loop has momentum $p_c$, also independent. In the last line the prefactor is now $-ip_{c,\mu}$. This substitution is checked separately for both scalar attachments and all spin and momentum components. [controls.py](controls.py) also tests every other cubic vertex and the four-field gauge defect. Only the two orders of the three-field defect with `Y2_P` survive.

There are two parity signs. With $\Delta_{\rm BRST}$ moved past the odd source the Ward contribution equals minus the raw marked graph. The gauge variation of $\bar\phi\,\bar\lambda\,V$ also has a minus sign on $\partial c$. Thus the counterterm that cancels the breaking has coefficient
$$
 \delta^C_A N_{BDE}
 +\big(\rho_B(\rho_E^T+\rho_E)\rho_D\big)^C{}_A .
$$
The source equation subtracts it. Omitting the second placement amounts to differentiating only the first factor in the displayed scalar product. In a lone adjoint the two placements cancel by symmetry, even in a complex basis.

There is no BRST operator defect for the invariant physical scalar contracted with the curvature. The two-field and three-field BRST insertions on the unvaried scalar–curvature source have no allowed cycles with outputs $(\bar\phi,c)$ and $(\bar\phi,V,c)$. Its antifield term leaves only a single quantum scalar at the source, which cannot be a vertex in a one-particle irreducible cycle. This leaves no forced gauge correction on that source in this projection. In particular one cannot add a new $\bar\phi\,\bar\lambda\,V$ coefficient to the varied operator while preserving its BRST identity and the two-field derivative coefficients. Its linear gauge variation would change the coefficient of $\partial c$.

## 4. Cancellation on the rings

Read an ordered path of three representation factors in [graphs.json](graphs.json) along the matter line. The two operator-defect sequences `Y1_P, Pg_P, Y2_P` and its reverse contribute $+1/6$ each to the transposed path and $-1/6$ each to the ordinary path. The two rigid-defect sequences `DeltaS3, Pg_P, Y2_P` and its reverse give $+1/3$ each and $+1/6$ each respectively. Thus the transposed path has coefficient $1$ and the ordinary path from these four orders has coefficient $0$. The two scalar placements in the varied-source diagram with `Pg_P` each have raw coefficient $-1/2$ per ordering. Their restoring coefficients were derived from the separate gauge equation, without using the ring discrepancy as input.

The [full ring calculation](restore.py) checks the vanishing of the residues using [formal commutators](colour57.py). It also verifies the spin matrix factor on every individual network and the cancellation of terms with the explicit hatted gluon coupling. The bulk and varied-source calculation uses the same independent checks of the two propagator orientations. All local results refer to this component convention and fixed lower source normalization.
