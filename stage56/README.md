# Stage 56. A free coefficient on the hatted gluon vertex

[Single-field action](chiral.py) · [Gauge breaking](defect.py) · [Every source coefficient](cells.json) · [900 cases](transport.log) · [Polynomial comparison](pairing.py)

Use [the chiral Majorana continuation of Stage 36](../stage36/ch3_1_4/majmodel.py) with its constant symmetric reference pairing. Keep an arbitrary coefficient on $\mathcal L_{\hat V}$ of [Paper I](../papers/I_dr_axiomatic/sections/s09_general.tex). At coefficient zero this is variant A, at coefficient one variant H. It suffices to record the power of the vertex. No interpolation from special values is used.

## 1. Three-field gauge breaking

For a generator $\rho$ write $S=(\rho+\rho^T)/2$ and $A=(\rho-\rho^T)/2$ with the transpose taken in the reference pairing. In the engine convention use the [two insertions](../stage36/ch3_1_4/majmodel.py#L177-L188)
$$
 B_S=c^C\bar\Psi\,\hat\gamma^m\gamma_5 S_C\hat\partial_m\Psi,
 \qquad
 B_A=(\hat\partial_m c^C)\bar\Psi\,\hat\gamma^m A_C\Psi .
$$
These are components in the fixed reference frame. In particular $A_C$ need not be the whole generator.

On varying the two fermions in the hat kinetic action, reverse the first bilinear and integrate its derivative by parts. This leaves the derivative of the product of ghost and spinor. Its term with the derivative on the ghost projects to $-gB_A$ by exchanging the two Majorana slots. In the undifferentiated ghost term the antisymmetric generator gives
$$
 -g c^C\bar\Psi\,\hat\gamma^m A_C\hat\partial_m\Psi
 =-\tfrac g2 c^C\hat\partial_m
       \big(\bar\Psi\,\hat\gamma^m A_C\Psi\big)
 \quad\longrightarrow\quad \tfrac g2 B_A .
$$
The symmetric generator gives $-g B_S$. Varying the explicit hatted gluon gives $g B_A/2$. The barred vertex cancels the barred kinetic variation. Thus the cubic gauge defect in powers zero and one of the vertex coefficient is
$$
 \left(-gB_S-\tfrac g2B_A,\quad \tfrac g2 B_A\right).
$$
[defect.py](defect.py) antisymmetrizes both spinor attachments and substitutes $p_c=-p-q$ before comparing the coefficient of each barred momentum, each hat word and each orientation of the colour matrix. There are 13 terms in the first comparison and one in the second. In a real orthogonal frame $S=0$. Only the full vertex then cancels the remaining breaking in a nontrivial representation.

## 2. Two-field Ward coefficient, arbitrary plus jets

[transport.py](transport.py) retains the coupling degree and kinematics of [Stage 52](../stage52/POLE.md). The only additional quartic gauge breaking comes from the explicit hatted vertex. At coupling degree two it would be attached to the linear two-letter source and bivalent mixings only. None of those slots and none of the external slots absorbs $\hat V$. The quadratic matter variation vanishes [in 20 independent components](chiral.log). The graph sum still includes the uncombined quadratic variation and the individual hat terms of the rigid transformation. Two ordinary cubic vertices bound the degree in the hatted gluon coupling by two.

Of 150,240 Wick contractions, 24,608 have multiple mixings and give no pole candidates. After summing, no quadratic dependence on the hatted gluon coupling survives. The zeroth and first powers are separated under `0` and `1` in [cells.json](cells.json). No orthogonality relation is imposed on the colour tensors.

* The constant term equals the sterile result pointwise in all 58 nonzero entries. In 12 additional entries the gauge and rigid defects cancel one another. For example the two column–column and row–row contractions in $\bar\phi\,\hat\psi_+$ have respectively $+i\sqrt2(b_1c_2-b_2c_1)/2$ from the ghost channel and its negative from the two-gaugino channel, with $g^2/(16\pi^2)$ removed.
* The linear term occurs only in $\mathfrak f\,\hat\psi_+$ and $\hat\psi_+\,\mathfrak f$. In each of their two external orders the ordinary network carries $-1/2$ times the [Stage 55 divergence](../stage55/README.md#2-rational-comparison-before-and-after-integration). Its reference transpose carries $+1/2$ times that divergence. Here transpose means only the interchange of the row and column in the single representation factor. [pairing.py](pairing.py) checks these identities before integration, including all source derivatives. Every boundary flux vanishes. Keeping only the change to the gauge defect fails the integrated test.
* The independent divided-difference and integration-by-parts tests give zero in all 24 exponential coefficients of the linear change and all 24 differences between the constant part and the heat kernel.

Thus the projected two-field coefficient of $s_1$ is independent of the coefficient of $\mathcal L_{\hat V}$ for an arbitrary complex representation. Gauge invariance of the renormalized theory additionally requires the bulk and source Ward identities. This computation has no three-field projection.

Run `python3 stage56/check.py`. Only the last check reads Stage 52 densities, after the chiral Wick expansion and direct heat-kernel comparison have finished.
