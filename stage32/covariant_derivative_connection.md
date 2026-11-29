# Original covariant derivative connection: the complete first bubble

This calculation supplies the connection-source contribution omitted from
the ordinary derivative family in
[Stage 31](../stage31/q3_derivative_selfenergy.md). It evaluates both
ordered sources with one covariant derivative, at one loop and order
\(g^2\), into the original outputs
\(\Lambda_c^C(p),\Lambda_d^D(-p)\). Both spinor indices remain open.
The external momentum has arbitrary barred and hatted components and
\(p^2\ne0\). The total source momentum is zero.

The action, source embedding, Feynman gauge and integration measure are
those of [Stage 25](../stage25/conventions.py) and
[the original source calculation](../stage29/source_pole.md). The result
is a source kernel in that fixed convention; it does not by itself give
a physical quantum charge.

## 1. Expand the original covariant derivative

The adjoint convention is

\[
(D_R\Lambda)^A=\partial_R\Lambda^A+
g\sum_{x,y}F_{Axy}V_R^x\Lambda^y,
\qquad
D_{+\dot r}=\sigma^R_{+\dot r}D_R.
\tag{1}
\]

Here \(R\) is barred, as required by the original spinor derivative.
Thus the two source operators have the exact expansions

\[
\begin{aligned}
(D_{+\dot r}\bar\lambda^A_{\dot a})\bar\lambda^B_{\dot b}
={}&(\partial_{+\dot r}\bar\lambda^A_{\dot a})\bar\lambda^B_{\dot b}
+g\sigma^R_{+\dot r}\sum_{x,y}F_{Axy}
V_R^x\bar\lambda^y_{\dot a}\bar\lambda^B_{\dot b},\\
\bar\lambda^A_{\dot a}(D_{+\dot r}\bar\lambda^B_{\dot b})
={}&\bar\lambda^A_{\dot a}(\partial_{+\dot r}\bar\lambda^B_{\dot b})
+g\sigma^R_{+\dot r}\sum_{x,y}F_{Bxy}
V_R^x\bar\lambda^A_{\dot a}\bar\lambda^y_{\dot b}.
\end{aligned}
\tag{2}
\]

The bosonic vector has been moved to the left without permuting the two
source fermions. Differentiating a further ordered covariant derivative
also differentiates its connection. For example, before contraction
with the two spinor derivative matrices,

\[
\begin{aligned}
(D_R D_S\Lambda)^A={}&\partial_R\partial_S\Lambda^A\\
&+g\sum_{x,y}F_{Axy}
\bigl[(\partial_R V_S^x)\Lambda^y
+V_S^x\partial_R\Lambda^y+V_R^x\partial_S\Lambda^y\bigr]\\
&+g^2\sum_{x,y,u,v}F_{Axy}F_{yuv}
V_R^xV_S^u\Lambda^v.
\end{aligned}
\tag{3}
\]

The certificate implements this ordered Leibniz expansion for every
finite word. The counts for zero through four derivatives are
\(1,2,5,15,52\). This tree identity supplies source vertices; it is
not a rule for replacing derivatives inside an already renormalized
ordinary kernel.

## 2. Original graph census and signs

Each connection source in (2) has the field slots
\((\Lambda,\Lambda,V)\). At one loop, order \(g^2\), and with two
gaugino outputs, the sole irreducible topology joins this source to one
original action vertex by one vector and one gaugino line. One source
fermion is external. The remaining output is on the action vertex.

The ordinary cubic species census explicitly includes the pure gauge,
ghost, matter-vector, scalar-vector, two gauge-Yukawa, auxiliary-scalar,
two superpotential-Yukawa and two superpotential-auxiliary vertices.
Only the original gaugino-vector vertex permits these external fields
and two internal source/action lines. Antifields cannot be contracted
as internal fields. There is no proper ultraviolet subgraph; the proper
forest consists of the empty forest.

The original vertex and propagators, with the action weight
\(\exp(S/\hbar)\), are

\[
\frac g2F_{UxC}\Lambda_i^U V_R^x\Lambda_j^C
(C_d\gamma^R)_{ij},
\qquad
\frac{\delta^{xy}\delta_{RS}}{k^2},
\qquad
\frac{-i\slashed k C_d^{-1}}{k^2}.
\tag{4}
\]

In particular, the vector propagator is positive: its Feynman-gauge
kinetic kernel in \(S\) is \(-k^2\delta_{RS}\), and the Gaussian with
weight \(\exp(S)\) has covariance minus the inverse kernel.
The source embedding row \(e_{\bar\lambda_{\dot a}}^T\) in the
formulas below is the same original row used in Stage 29, including its
original hatted source endpoint. No row is applied to either output.

There are eight labelled contractions for each derivative placement:
two choices of the internal source fermion, two choices of the internal
Majorana slot in the action vertex, and two assignments of the ordered
outputs. The two action choices cancel the vertex factor \(1/2\),
with their respective Wick and antisymmetric-colour signs.
The action expansion has factor \(1\).

For the direct assignment, the action output is \(C,c,p\) and the
untouched source output is \(D,d,-p\). Before the scalar first moment,
the four original endpoint possibilities give

| Derivative placement | Internal source fermion | Colour and phase | Open spinor rows |
|---|---|---|---|
| First source factor | First | \(+i\delta^{BD}\sum_{x,y}F_{Axy}F_{Cxy}\) | \((e_{\bar\lambda_{\dot a}}^T\slashed p\gamma_R)_c(e_{\bar\lambda_{\dot b}}^T)_d\) |
| First source factor | Second | \(+i\sum_xF_{AxD}F_{BxC}\) | \((e_{\bar\lambda_{\dot b}}^T\slashed p\gamma_R)_c(e_{\bar\lambda_{\dot a}}^T)_d\) |
| Second source factor | First | \(-i\sum_xF_{BxD}F_{AxC}\) | \((e_{\bar\lambda_{\dot a}}^T\slashed p\gamma_R)_c(e_{\bar\lambda_{\dot b}}^T)_d\) |
| Second source factor | Second | \(-i\delta^{AD}\sum_{x,y}F_{Bxy}F_{Cxy}\) | \((e_{\bar\lambda_{\dot b}}^T\slashed p\gamma_R)_c(e_{\bar\lambda_{\dot a}}^T)_d\) |

For example, contraction of the first source fermion in the first row
produces \(-iF_{Axy}F_{yxC}\). The identity
\(F_{yxC}=-F_{Cxy}\) gives its displayed positive sign.
For the second row, moving the untouched first source fermion to the
second output position reverses the Wick sign. Both action orientations
are included explicitly in the certificate.

## 3. Exact continued bubble

Route the internal source fermion momentum as \(k\), and the vector
momentum as \(p-k\). Momentum conservation holds at the original source
and action vertices for every barred and hatted component. With
\(4-2\epsilon\) integration dimensions,

\[
\begin{aligned}
&\left(\frac{e^{\gamma_{\rm E}}\mu^2}{4\pi}\right)^\epsilon
\int\frac{\mathrm d^{4-2\epsilon}k}{(2\pi)^{4-2\epsilon}}
\frac{k_N}{k^2(k-p)^2}\\
&\quad=\frac{p_N}{16\pi^2}
e^{\gamma_{\rm E}\epsilon}\left(\frac{\mu^2}{p^2}\right)^\epsilon
\frac{\Gamma(\epsilon)\Gamma(2-\epsilon)\Gamma(1-\epsilon)}
{\Gamma(3-2\epsilon)}\\
&\quad=\frac{p_N}{32\pi^2}
e^{\gamma_{\rm E}\epsilon}\left(\frac{\mu^2}{p^2}\right)^\epsilon
\frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}{\Gamma(2-2\epsilon)}.
\end{aligned}
\tag{5}
\]

The first equality follows from a Feynman parameter and the shifted
mean \(k_N=(1-x)p_N\). The beta integral is
\(\int_0^1x^{-\epsilon}(1-x)^{1-\epsilon}\,\mathrm dx\).
The second equality also follows directly by adding the original
integral to its change of variables \(k\mapsto p-k\).
Both derivations hold in the nonempty absolute convergence strip
\(1/2<\operatorname{Re}\epsilon<1\), and define the displayed
meromorphic continuation to the ultraviolet pole.

Let \(\operatorname{Coeff}_{\epsilon^j}\) mean the coefficient of
\(\epsilon^j\) in a Laurent expansion. The Laurent coefficients of
the scalar factor in the last line are exactly

\[
\begin{aligned}
\operatorname{Coeff}_{\epsilon^{-1}}\!\left[
e^{\gamma_{\rm E}\epsilon}\left(\frac{\mu^2}{p^2}\right)^\epsilon
\frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}{\Gamma(2-2\epsilon)}
\right]&=1,\\
\operatorname{Coeff}_{\epsilon^{0}}\!\left[
e^{\gamma_{\rm E}\epsilon}\left(\frac{\mu^2}{p^2}\right)^\epsilon
\frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}{\Gamma(2-2\epsilon)}
\right]&=2-\log\frac{p^2}{\mu^2}.
\end{aligned}
\tag{6}
\]

The momentum slash in the result is the full original Clifford
contraction,

\[
\slashed p=\bar\gamma^N\bar p_N+\hat\gamma^N\hat p_N.
\tag{7}
\]

Although \(R\) is barred, \(N\) in (5) and (7) is unrestricted.
There is no internal Clifford trace or dimension-dependent tensor
identity hidden in the bubble. In particular, the hatted term is not
multiplied by an explicit \(\epsilon\) and survives as an open tensor.

## 4. Both full source kernels

For the connection term in
\((D_{+\dot r}\bar\lambda^A_{\dot a})\bar\lambda^B_{\dot b}\),
the complete coefficient of the two ordered open outputs is

\[
\begin{aligned}
&\frac{i g^2}{32\pi^2}
e^{\gamma_{\rm E}\epsilon}\left(\frac{\mu^2}{p^2}\right)^\epsilon
\frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}{\Gamma(2-2\epsilon)}
\sigma^R_{+\dot r}\Bigg[\\
&\quad\delta^{BD}\sum_{x,y}F_{Axy}F_{Cxy}
(e_{\bar\lambda_{\dot a}}^T\slashed p\gamma_R)_c
(e_{\bar\lambda_{\dot b}}^T)_d\\
&\quad+\sum_xF_{AxD}F_{BxC}
(e_{\bar\lambda_{\dot b}}^T\slashed p\gamma_R)_c
(e_{\bar\lambda_{\dot a}}^T)_d\\
&\quad+\delta^{BC}\sum_{x,y}F_{Axy}F_{Dxy}
(e_{\bar\lambda_{\dot a}}^T\slashed p\gamma_R)_d
(e_{\bar\lambda_{\dot b}}^T)_c\\
&\quad+\sum_xF_{AxC}F_{BxD}
(e_{\bar\lambda_{\dot b}}^T\slashed p\gamma_R)_d
(e_{\bar\lambda_{\dot a}}^T)_c
\Bigg].
\end{aligned}
\tag{8}
\]

For the connection term in
\(\bar\lambda^A_{\dot a}(D_{+\dot r}\bar\lambda^B_{\dot b})\),
the complete coefficient is

\[
\begin{aligned}
&-\frac{i g^2}{32\pi^2}
e^{\gamma_{\rm E}\epsilon}\left(\frac{\mu^2}{p^2}\right)^\epsilon
\frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}{\Gamma(2-2\epsilon)}
\sigma^R_{+\dot r}\Bigg[\\
&\quad\sum_xF_{BxD}F_{AxC}
(e_{\bar\lambda_{\dot a}}^T\slashed p\gamma_R)_c
(e_{\bar\lambda_{\dot b}}^T)_d\\
&\quad+\delta^{AD}\sum_{x,y}F_{Bxy}F_{Cxy}
(e_{\bar\lambda_{\dot b}}^T\slashed p\gamma_R)_c
(e_{\bar\lambda_{\dot a}}^T)_d\\
&\quad+\sum_xF_{BxC}F_{AxD}
(e_{\bar\lambda_{\dot a}}^T\slashed p\gamma_R)_d
(e_{\bar\lambda_{\dot b}}^T)_c\\
&\quad+\delta^{AC}\sum_{x,y}F_{Bxy}F_{Dxy}
(e_{\bar\lambda_{\dot b}}^T\slashed p\gamma_R)_d
(e_{\bar\lambda_{\dot a}}^T)_c
\Bigg].
\end{aligned}
\tag{9}
\]

The last two lines inside each bracket are the full external exchange.
Fermionic exchange contributes a minus sign, and the first moment at
action-output momentum \(-p\) contributes a second minus sign. The
displayed formulas include both signs. Exchanging just the output
indices while retaining the action-output momentum is incorrect.

Equations (6), (8) and (9) give the pole and finite parts explicitly.
For (8), the common pole coefficient is
\(i g^2/(32\pi^2\epsilon)\), and the common finite coefficient is
\(i g^2[2-\log(p^2/\mu^2)]/(32\pi^2)\); for (9), both have the
opposite sign. They multiply the full displayed colour and spinor
brackets, including \(\sigma^R_{+\dot r}\).
The strict source counterterm has the negative pole coefficient.
There is no lower counterterm insertion in this primitive bubble.
The pole is polynomial and linear in the full external momentum.

## 5. Checks and the remaining covariant calculation

The original source identity

\[
\sum_A\left[
(D_{+\dot r}\bar\lambda^A_{\dot a})\bar\lambda^A_{\dot b}
+\bar\lambda^A_{\dot a}(D_{+\dot r}\bar\lambda^A_{\dot b})
\right]
=\partial_{+\dot r}\sum_A
\bar\lambda^A_{\dot a}\bar\lambda^A_{\dot b}
\tag{10}
\]

implies cancellation of the two connection sources in this particular
invariant contraction. Equations (8) and (9) satisfy it before any
external spinor contraction. This is only a check; the uncontracted
colour tensors in (8) and (9) are the result. Independently, exchanging
the two original source factors turns (8) into minus (9), as required
by their original fermion order.

The executable certificate reproduces all sixteen labelled contractions,
the complete cubic-species census, every entry of the open spinor
matrices with one and three hatted directions and two original source
states, the independent Wick sign obtained by removing the contracted
pair, and the two exact integral reductions. Finite matrix
representations test the Clifford identities; they do not replace the
continued-dimensional integration.

```bash
python stage32/covariant_derivative_connection.py --check
```

This nonzero connection kernel must be added to the ordinary derivative
triangle when assembling this two-gaugino source block. Higher ordered
words also require derivatives on connection vectors as in (3).
At higher loops, source/action vertex corrections, vector-line
polarization, selfenergies on the internal gaugino line, and their
proper source and bulk forests must be calculated. Three-field and
other output blocks remain necessary for the full source Ward identity.
Equations (8) and (9) therefore close the first omitted connection
amplitude, without asserting the complete physical \(Q_1,Q_2,Q_3\).
