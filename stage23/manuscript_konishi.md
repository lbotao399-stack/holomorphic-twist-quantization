# Direct physical Konishi coefficient

`manuscript_konishi.py` computes the local one-loop, two-background contribution for the fixed source

$$
\eta\,\bar\phi_I\bigl(\psi_+^I+i\sqrt2\,\bar F^{\ddagger I}\bigr),
\qquad |\eta|=1,
\qquad W=\bar W=0.
$$

It uses the literal source-action cubic vertices from `manuscript_cubic.py`, the manuscript's own free matrices and propagators, and the closed Gaussian proper-time integrals in `stage12/integrals.py`. It imports no old-engine cubic coefficient or letter dictionary. All twelve loop/external momentum components remain symbolic over the exact coefficient field $\mathbb Q(i,\sqrt2)$; the gauge coupling is an independent variable.

## Result and sign

The computed classical-vertex contribution to the **total fixed-twist BV coefficient** $s_1$ in the local two-background channel is

$$
\frac{i\sqrt2\,g^2}{32\pi^2}
\operatorname{tr}_{\mathcal R}
\bigl((\partial_{+\dot a}c)\bar\lambda^{\dot a}\bigr).
$$

The sign is fixed using the odd source:

$$
(Q_{\mathrm{BV}}+\delta)(\eta\mathcal O)
=-\eta(Q_{\mathrm{BV}}+\delta)\mathcal O.
$$

The complete internal colour sum uses the four trace-dual matrix units of $\mathfrak{gl}(2)$. The source identifies the first and third internal colours, leaving all 16 assignments of the two independent internal colours. For external colours $E_1{}^2,E_2{}^1$, the manuscript's $t=i\rho$ gives

$$
\operatorname{tr}_{\mathrm{ad}}
\bigl(t(E_1{}^2)t(E_2{}^1)\bigr)=-4.
$$

For example the computed source-defect coefficient of
$c(p_1)\bar\lambda_{\dot-}(p_2)\eta$ is

$$
\frac{2\sqrt2g^2}{16\pi^2}(i p_{1,0}-p_{1,3})
=-\frac{i\sqrt2g^2}{32\pi^2}(-4)(p_{1,0}+i p_{1,3}).
$$

The last expression exhibits the odd-source minus sign, the nonzero colour factor, and the physical Fourier symbol of $\partial_{+\dot+}$. The program verifies the same tensor coefficient on every surviving component; it does not infer the answer from this single component alone.

The free physical matrices independently give

$$
(Q_{\mathrm{BV}}+\delta)V_{+\dot a}
=\partial_{+\dot a}c-2\bar\lambda_{\dot a},
\qquad
(Q_{\mathrm{BV}}+\delta)\bar\lambda_{\dot a}=0.
$$

Consequently the checked polynomial identity is

$$
\begin{aligned}
&\frac{i\sqrt2g^2}{32\pi^2}
 \operatorname{tr}_{\mathcal R}
 ((\partial_{+\dot a}c)\bar\lambda^{\dot a})
-\frac{i\sqrt2g^2}{16\pi^2}
 \operatorname{tr}_{\mathcal R}
 (\bar\lambda_{\dot a}\bar\lambda^{\dot a})\\
&\qquad=(Q_{\mathrm{BV}}+\delta)
 \left(\frac{i\sqrt2g^2}{32\pi^2}
 \operatorname{tr}_{\mathcal R}
 (V_{+\dot a}\bar\lambda^{\dot a})\right).
\end{aligned}
$$

Thus the computed total-BV contribution has free-cohomology coefficient
$i\sqrt2g^2/(16\pi^2)$ multiplying
$\operatorname{tr}_{\mathcal R}(\bar\lambda_{\dot a}\bar\lambda^{\dot a})$.
For the reference colours its polarized trace is

$$
-8\bigl(\bar\lambda_{\dot+}(p_1)\bar\lambda_{\dot-}(p_2)
       -\bar\lambda_{\dot-}(p_1)\bar\lambda_{\dot+}(p_2)\bigr),
$$

including both external orderings. The singlet source with two gauge insertions has the unique colour tensor $\operatorname{tr}_{\mathcal R}(t_A t_B)$. Its nonzero reference value therefore determines the same coefficient for any $\mathcal R$.

The raw term contains the gauge ghost and has ordinary ghost number one. It is not by itself a Noether-charge coefficient. Splitting the free differential by ordinary ghost number, the program verifies separately

$$
\begin{aligned}
D_0\operatorname{tr}_{\mathcal R}(V_{+\dot a}\bar\lambda^{\dot a})
 &=\operatorname{tr}_{\mathcal R}((\partial_{+\dot a}c)\bar\lambda^{\dot a}),\\
D_1\operatorname{tr}_{\mathcal R}(V_{+\dot a}\bar\lambda^{\dot a})
 &=-2\operatorname{tr}_{\mathcal R}(\bar\lambda_{\dot a}\bar\lambda^{\dot a}).
\end{aligned}
$$

Here $D_0$ is the ordinary BRST component and $D_1$ is the coefficient of the rigid supersymmetry ghost, at tree level. The representative correction

$$
\bar\phi_I(\psi_+^I+i\sqrt2\bar F^{\ddagger I})
\longmapsto
\bar\phi_I(\psi_+^I+i\sqrt2\bar F^{\ddagger I})
-\hbar\frac{i\sqrt2g^2}{32\pi^2}
 \operatorname{tr}_{\mathcal R}(V_{+\dot a}\bar\lambda^{\dot a})
$$

cancels the checked ordinary-ghost-one defect and induces the Noether contribution
$+\hbar i\sqrt2g^2\operatorname{tr}_{\mathcal R}(\bar\lambda_{\dot a}\bar\lambda^{\dot a})/(16\pi^2)$.
This conclusion concerns the indicated contribution and representative correction; full BRST descent and current/source matching remain separate requirements.

Before specializing the rigid ghost, the homogeneous source is
$\bar\phi_I(\psi_+^I+i\sqrt2\,\epsilon\bar F^{\ddagger I})$.
The rigid ghost has $(\Delta,J_L,\mathrm{gh},R)=(-1/2,1/2,1,1)$.
Each source term and $\operatorname{tr}_{\mathcal R}(V_{+\dot a}\bar\lambda^{\dot a})$
has $(\Delta,J_L,\mathrm{gh},R)=(5/2,1/2,0,-1)$ and odd parity.
The correction therefore has the required charges; the computation above sets this rigid ghost to one.

## Wick and source factors

The two cubic vertices and the completed source insertion are even. For distinct external momenta, the two vertex assignments cancel the factorial:

$$
\tfrac12(I_1I_2+I_2I_1)=I_1I_2.
$$

The two unmarked propagator contractions are even and commute; their two orders similarly cancel the $1/2!$ from the Wick exponential. Both assignments of the distinct source fields and all three marked heat-edge positions are included. The script directly applies these full contraction operators to the product of the three vertices and compares with the triangle algorithm, separately for physical and holomorphic propagators. All six comparisons pass. Another 512 exact checks, with and without the odd source, verify

$$
[Q_{\mathrm{BV}}+\delta,\partial_P]=q^2\Delta_{\mathrm{physical}}
$$

on the paired matter coordinates. These checks fix the sign and combinatorial factor independently of the known Konishi coefficient.

Both the $1/\epsilon$ coefficient and the $\log(3/2)$ coefficient vanish. The projected physical and holomorphic answers agree exactly. The source equals its free cohomological projection, so a contact tree cannot attach to either source leg.

## Other classical-vertex topologies and scope

There are two possible interaction contents for a connected one-loop graph with this bivalent matter source and two gauge-background outputs: two cubic vertices, or one quartic vertex. For two cubic vertices the source has internal degree two, because neither source leg can be a gauge-background output.

If the two backgrounds are on different cubic vertices, both must be gauge–matter vertices; all three internal degrees are two, giving the triangle already computed. If both backgrounds are on one vertex, that vertex must be pure gauge, with internal degree one; the other gauge–matter vertex has internal degree three. The non-tadpole topology is a source–matter bubble attached by a gauge bridge to the pure-gauge vertex. Its full colour factor is identically

$$
C^A{}_{BC}\operatorname{tr}_{\mathcal R}(t_A)
=\frac{1}{i}\operatorname{tr}_{\mathcal R}([t_B,t_C])=0.
$$

This kills every marked-edge placement before integration, including a marked heat bridge. A self-tadpole at the vertex of internal degree three would put the source between that vertex and the pure-gauge vertex. The latter's remaining gauge-multiplet coordinate, which can be an antifield, would then have to contract with a matter source leg. The free gauge/matter block decomposition makes that contraction zero. Finally, quartic vertices have no external $c$ or $\bar\lambda$ endpoint, so the source-plus-quartic topology is absent in this channel.

These exclusions establish the classical-vertex local two-background contribution, with its free-cohomology identification and the displayed BRST representative correction. A finite one-loop change of the source, with its classical normalization fixed, shifts the total-BV answer by the classical differential of that source counterterm.

The program does **not** compute the three-background non-Abelian box completion, full source BRST descent, or insertions of independently chosen finite bulk quantum counterterms. It does not establish the entire raw Noether differential in an arbitrary fixed renormalization prescription. The displayed $V\bar\lambda$ functional is an exact-difference witness and a specified BRST representative correction; it is not itself a closed source counterterm. Full physical/source/current matching remains governed by the renormalized transfer hypotheses.

Run `python stage23/manuscript_konishi.py`. The complete numerators, integrated coefficients, checks and scope are saved in `manuscript_konishi.json`; `manuscript_konishi.log` records the run.
