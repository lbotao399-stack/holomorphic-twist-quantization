# The ordinary mixed-source pole with open hatted momentum

The original ordinary source
\(\mathfrak f^A\bar\lambda^B_{\dot a}\) has a nonzero one-loop
counterterm at coupling degree one. Its complete ultraviolet pole
is

\[
\boxed{
\frac{igF_{ABC}}{16\pi^2\varepsilon}\,
\frac16
\left[e_{\bar\lambda_{\dot a}}^{\mathsf T}
(\bar{\slashed p}+\hat{\slashed p})
\slashed H(p)\right]_b .}
\tag{1}
\]

The output index \(b\) is the full original gaugino spinor index.
Here \(e_{\bar\lambda_{\dot a}}^{\mathsf T}\) selects the original
input barred-gaugino component; it does not remove any output.
\(H_\mu(p)\) is the existing original linear field-strength
coefficient:

\[
H_\mu(p)=
-\frac12
\left(\sigma^\nu_{+\dot+}\sigma^\mu_{+\dot-}
     -\sigma^\nu_{+\dot-}\sigma^\mu_{+\dot+}\right)\bar p_\nu.
\tag{2}
\]

Every hatted component of the external momentum in (1) is retained.
The minimal subtraction counterterm is the negative of (1).

[chiral_mixed_open_pole.py](chiral_mixed_open_pole.py) and its
[certificate](chiral_mixed_open_pole.json) pass 101 exact checks.
They retain all eight and sixteen open spinor entries in one- and
three-hat realizations. The physical entries are independently
recalculated with the frozen original Wick engine for both source
dotted components and three unrestricted rational momenta.

## 1. Original vertex, colour and Wick signs

The source slots are the original ordered vector and barred
gaugino. The action vertex has slots
\((\Lambda,V,\Lambda)\), tensor \(C_d\gamma_\mu/2\), and its
original antisymmetric colour factor.

When the source fermion attaches to the first action fermion,
the Wick sign is \(+1\) and the colour is
\(F_{BAC}=-F_{ABC}\). The fermion propagator supplies
\(-i\slashed k C_d^{-1}\). This attachment therefore contributes
\(+igF_{ABC}/2\) times the spinor chain.

Attaching it to the last action fermion gives Wick sign \(-1\)
and colour \(F_{CAB}=F_{ABC}\). The complete barred
\(C_d\gamma_\mu\) tensor is symmetric, so this attachment gives
the same \(+igF_{ABC}/2\). Their sum is \(+igF_{ABC}\).
The nonlinear source's only source-only contraction has
\(F_{Axx}=0\).

The complete original bubble numerator is consequently
\[
igF_{ABC}
\left[e_{\bar\lambda_{\dot a}}^{\mathsf T}
\slashed k\gamma^\mu\right]_b H_\mu(p-k).
\tag{3}
\]
Both \(\slashed k\) and the denominator momentum \(p-k\)
are full dimensional quantities. The field-strength tensor
in (2) is the original barred one.

## 2. Exact full-dimensional tensor integral

The complete massless tensor identity is
\[
\int\frac{\mathrm d^d k}{(2\pi)^d}
\frac{k_M(p-k)_N}{k^2(p-k)^2}
=
\frac{(d-2)p_Mp_N+p^2\delta_{MN}}{4(d-1)}
\int\frac{\mathrm d^d k}{(2\pi)^d}
\frac1{k^2(p-k)^2}.
\tag{4}
\]
It follows by the full-dimensional Feynman shift. In
\(d=4-2\varepsilon\), the two mean coefficients are
\[
\frac{\int_0^1\mathrm dx\,
 x^2[x(1-x)]^{-\varepsilon}}
 {\int_0^1\mathrm dx\,[x(1-x)]^{-\varepsilon}}
=\frac{2-\varepsilon}{2(3-2\varepsilon)},
\]
\[
\frac12-\frac{2-\varepsilon}{2(3-2\varepsilon)}
=\frac{d-2}{4(d-1)}.
\]
The metric coefficient in (4) is \(1/[4(d-1)]\).
No hatted part of \(k\cdot p\) or \(p^2\) has been removed.

The original matrices give the complete row identity
\[
e_{\bar\lambda_{\dot a}}^{\mathsf T}
\sum_{\mu,\nu=0}^{3}\gamma^\nu\gamma^\mu
\frac{\partial H_\mu(p)}{\partial\bar p_\nu}=0
\qquad(\dot a=\dot+,\dot-).
\tag{5}
\]
Thus the metric term in (4) vanishes, including its full
factor \(p^2=\bar p^2+\hat p^2\). The remaining term is
the full open row in (1).

The pole coefficient equals \(1/6\). This statement does
not set the finite ordinary bubble to zero. In the measure
\[
\left(\frac{e^{\gamma_{\rm E}}\mu^2}{4\pi}\right)^\varepsilon
\frac{\mathrm d^{\,4-2\varepsilon}k}{(2\pi)^{4-2\varepsilon}},
\]
the exact scalar coefficient multiplying
\(igF_{ABC}e_{\bar\lambda_{\dot a}}^{\mathsf T}
\slashed p\slashed H(p)/(16\pi^2)\) is
\[
\frac{1-\varepsilon}{2(3-2\varepsilon)}
e^{\gamma_{\rm E}\varepsilon}
\left(\frac{\mu^2}{p^2}\right)^\varepsilon
\frac{\Gamma(\varepsilon)\Gamma(1-\varepsilon)^2}
     {\Gamma(2-2\varepsilon)}.
\tag{6}
\]
Subtracting its pole and taking the limit gives exactly
\[
\lim_{\varepsilon\to0}
\left[
\frac{1-\varepsilon}{2(3-2\varepsilon)}
e^{\gamma_{\rm E}\varepsilon}
\left(\frac{\mu^2}{p^2}\right)^\varepsilon
\frac{\Gamma(\varepsilon)\Gamma(1-\varepsilon)^2}
     {\Gamma(2-2\varepsilon)}
-\frac1{6\varepsilon}
\right]
=\frac5{18}-\frac16\log\frac{p^2}{\mu^2}.
\tag{7}
\]
Equation (7) is the finite part of the ordinary off-shell
amplitude. It is not an independently selected finite
source counterterm.

## 3. Consequence for further source matching

The pole in (1) contains both
\[
e_{\bar\lambda_{\dot a}}^{\mathsf T}
\bar{\slashed p}\slashed H(p)
\quad\text{and}\quad
e_{\bar\lambda_{\dot a}}^{\mathsf T}
\hat{\slashed p}\slashed H(p).
\]
The second term is a nonzero open evanescent operator.
Its existence prevents importing the purely barred
ordinary-source basis from the cubic field-strength
calculation into the mixed source calculation.

In particular, applying the continued transformation
to this open term can introduce further hatted Clifford
letters. Odd rank by itself is not a reason to remove
an open word before its remaining graph is sewn.
The classification and cographs of those transformed
terms belong to the separate mixed-channel matching
calculation.

```bash
python stage28/chiral_mixed_open_pole.py --check
```
