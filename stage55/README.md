# Stage 55. Changing the matter continuation in physical BMHV

[Two bare actions](majorana.py) · [Channel comparison](compare_schemes.log) · [Every density by source and external species](schemes.json) · [All fundamental traces](finite.json) · [Integrated adjoint coefficients](adjoint.json)

Use the [Stage 52 slot and momentum dictionary](../stage52/README.md#1-reading-a-coefficient). At one loop, coupling degree two, retain the two-field component on the plus plane with both exponentials unexpanded. For every orthogonal matter representation with invariant cubic tensors, the two BMHV continuations give the same integrated coefficients as each other and as the holomorphic heat kernel. The physical interpretation uses the BRST reduction and operator matching of [Stage 43](../stage43/OPERATORS.md).

## 1. Where the insertion changes

For the Majorana field $\Psi$ in the [Stage 26 action](../stage26/mmodel.py), the symmetric invariant matter pairing identifies the representation with its dual. Thus each generator satisfies $\rho(X)^T=-\rho(X)$ in an orthonormal frame for this pairing. Write the physical fermion kinetic term and rigid variation as
$$
 \frac12\Psi^T C_d\gamma^M\nabla_M\Psi,\qquad
 s_d\Psi=\Xi_F F+\gamma^M\Xi_\phi\nabla_M\bar\phi,\qquad
 s_d\bar F=\Xi_{\bar F}^TC_d\gamma^M\nabla_M\Psi
      -2ig\,\xi^\alpha\rho(\lambda_\alpha)\bar\phi .
$$
The spinors are the [component solutions](../stage52/vertices.py) of the barred transformation equations. Here $\nabla_M$ contains the hat gluon also. Gauge variation of the kinetic term gives the sum of the generator and its transpose, hence zero. Each spinor line has both numerator branches.

For a quadratic term take incoming momenta $p,-p$ on the spinor and scalar. Reversal of a word of $j$ hatted matrices gives $(-1)^j$ times its reversal in the hat factor. The only degree-two hat product is $(\Gamma\cdot\hat p)^2=-\hat p^2$. The free variation then has 70 scalar entries in 20 independent coefficients. All vanish. Removing the hatted term of $s_d\Psi$, that of $s_d\bar F$, or $s_d\phi$ leaves respectively 5, 1, 5 nonzero coefficients [by direct expansion](free.py). The operator defect is $E_O=s_d O_d-(s_0O)_d$. The hat contribution on $\hat\psi_+$ vanishes by the constant-spinor matrix element of one $\Gamma^m$. The four-dimensional superpotential term in $s_0\hat\psi_+$ is retained in the subtracted lift. A zero defect does not imply the interacting letter is a cycle.

[Stage 52](../stage52/README.md) instead couples the hat derivative to the sterile partner. The ordinary matter line now has only its barred numerator. The gauge defect of the mixed kinetic term supplies an external ghost. For example the `T1` coefficient of the two-matrix network `r(P,C,A,x0) r(P,D,B,x0)` in $\bar\phi\,\hat\psi_+\to c\,c$ is, with common factor $g^2/(16\pi^2)$ removed,
$$
 \left.\Delta_{\rm SUSY}\right|_{\bar\lambda\bar\lambda}^{\rm Majorana}
 =
 \left.\Delta_{\rm BRST}\right|_{\bar\lambda c}^{\rm sterile}
 =
 -\frac{i\sqrt2}{2}(b_1c_2-b_2c_1).
$$
The superscripts specify which action was varied. The output already includes $\bar\lambda_{\dot\alpha}\mapsto i p_{+\dot\alpha}c/2$. The other insertion contributions to this coefficient vanish in the respective schemes.

## 2. Rational comparison before and after integration

[The colour reduction](colour.py) expands transposes with their sign and reduces by the three identities
$$
 [\rho(X),\rho(Y)]=\rho([X,Y]),\qquad
 [X,[Y,Z]]+[Y,[Z,X]]+[Z,[X,Y]]=0,
$$
$$
 Y(\rho(X)u,v,w)+Y(u,\rho(X)v,w)+Y(u,v,\rho(X)w)=0
$$
and the last identity for the dual cubic. All 96 slot placements reduce to zero with 15 pivots. For the [pole extraction](../stage52/POLE.md) this is done separately for each external species and labelled momentum signature. No identities at fixed rank are used.

| Test | Majorana | Sterile |
|---|---:|---:|
| Ordered Wick contractions | 87,728 | 123,064 |
| Of these, two or more mixings | 5,472 | 18,976 |
| Pole candidates from those mixings | 0 | 0 |
| Nonzero poles before orthogonal reduction | 128 | 0 |
| Poles after reduction | 0 | 0 |
| One-site groups tested | 24 | 24 |
| Nonzero one-site sums | 0 | 0 |
| Ordered input and external channel cases | 900 | 900 |
| Input pairs with a nonzero projected class | 14 | 14 |
| Nonzero network, monomial and cell combinations | 70 | 70 |

The 36 input pairs give 66 identical nonzero densities and four differences. In the notation of [the triangle integral](../stage52/README.md#1-reading-a-coefficient), $y_C,y_W$ are the barycentric coordinates at the split and all-left corners and $y_Z=1-y_C-y_W$. Let $E$ be the exponent on that triangle. For $\mathfrak f\,\hat\psi_+$ take $h=y_W$ and for $\hat\psi_+\,\mathfrak f$ take $h=y_Z$. On the four entries in [divergence.log](divergence.log) the difference (sterile minus Majorana) multiplied by the exponential is
$$
 \frac{i(b_1c_2-b_2c_1)}2
 \left[
 \partial_{y_C}\big(y_C(1-y_C)h e^E\big)
 -\partial_{y_W}\big(y_C y_W h e^E\big)
 \right].
$$
Indeed $y_C(1-y_C)\partial_{y_C}h-y_C y_W\partial_{y_W}h=-y_C h$, hence the undifferentiated-exponential coefficient inside the brackets is $(1-4y_C)h$. The normal components on the axes contain $y_C$ or $y_W$ respectively. Their sum on the third edge contains $y_C y_Z$. The three boundary integrals vanish separately. [divergence.py](divergence.py) checks these polynomials with all eight momentum and source components independent.

[compare_schemes.py](compare_schemes.py) also checks the zero jets, the integrated cell, edge and corner forms, and the coefficients of distinct exponentials by [differentiating the divided difference](../stage52/endpoints.py). This last test uses 12 corner differences between actions, 14 against the heat kernel for Majorana and 26 for sterile. Equality at degenerate momenta follows by analyticity of the compact-simplex integrals. No finite jet cutoff enters.

## 3. Adjoint traces at finite rank

Use $F_{ijk}=\operatorname{tr}(t_i[t_j,t_k])$ and the adjoint $\rho(t_j)^i{}_k$ with the trace metric on the first slot. For the cubic use the sum of the two cyclic orientations $\operatorname{tr}(t_i\{t_j,t_k\})$ in the engine's `Yb`. This converts the symmetric vertex with its factor $1/2$ to [the trace vertex](../stage26/mmodel.py#L193-L209). The tables set the trace coupling $\bar y=1$ as in [mcompare.py](../stage26/mcompare.py).

In the full matrix algebra, contracting a generator with its trace dual gives
$$
 (t_i)^a{}_b(t^i)^c{}_d=\delta^a_d\delta^c_b.
$$
For traceless matrices subtract $N^{-1}\delta^a_b\delta^c_d$. In [matrix_traces.py](matrix_traces.py) the first term joins two traces or splits one trace. The subtraction deletes both slots without changing the connections. Each empty trace gives $N$. The marker `@` in [finite.json](finite.json) leaves the fundamental matrix product open. For instance `["@","CD"]` denotes $\mathbf 1\,\operatorname{tr}(t_Ct_D)$ and `["@CD"]` denotes $t_Ct_D$. The two capital letters label the exterior matrices.

For example the network `F(A,B,x0) F(C,D,x0)` gives $-N[t_C,t_D]$. For $\hat\psi_+\hat\psi_+$ the ordered matrix product on the first triangle has coefficient
$$
 \left(-N+\frac2N\right)g(b_1c_2-b_2c_1)
 \big(\bar\phi_1 c_2-\bar\phi_2 c_1\big)
$$
in the traceless case. The second triangle contributes the same expression with $-N+2/N$ replaced by $-2/N$. Inside the last parentheses the subscripts label sites. Both triangles and all trace structures must be retained at finite rank. The traceless $2\times2$ cubic vanishes by $\{t_i,t_j\}=\operatorname{tr}(t_it_j)\mathbf1$. [finite.py](finite.py) evaluates all 22 networks on matrix units and their transpose duals, projecting out the identity in the traceless case. Its [215,138 integer entries](finite.log) include both full and traceless matrices up to size four.

For the coefficient of $N t_Ct_D$, exchange the two momenta and multiply by the odd exchange sign when reversing the outgoing order. Divide by two because both labelled orderings were enumerated. [planar.py](planar.py) checks the separate terms of [split_density.json](../stage26/split_density.json), the totals in [density.json](../stage26/density.json) and all eight stored pairs of rational generating functions in [mcompare.json](../stage26/mcompare.json). It computes the two method-only entries left after the [interrupted comparison](../stage26/out/run_matter.log). In Stage 26 units the density for $2\mathfrak f\,\bar\lambda_{\dot1}$ is
$$
 g^2 (B_1 C_2-B_2 C_1)c_1c_2(B_1 y_2-C_1 y_3+C_1),
 \qquad y_2=y_Z,\quad y_3=y_W ,
$$
with the momenta now named $B,C$ as in [the adjoint table](adjoint.json). That for $\bar\phi\,\bar\phi$ is zero. The factor two on the gaugino converts its representative to the derivative of the ghost.

Run `python3 stage55/check.py` from the repository root. The historical files enter only as comparison targets. No graph pickles or fitted colour coefficients are inputs.
