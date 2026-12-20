# Stage 52. Physical BMHV one-loop operator on all ordered two-letter channels

[Exact pole](POLE.md) · [Wick sum](loop.py) · [900 input–output cases](all.log) · [Every nonzero density by insertion](densities.json) · [Direct exponential integrals](endpoints.log) · [Operator maps and degrees](../stage43/OPERATORS.md)

Use [Stage 25](../stage25/model.py) for spinors, the curvature and the Feynman gauge. Use [Stage 26](../stage26/chiral/smodel.py) for the sterile regularization of a general chiral representation, including reducible representations. The result concerns the **two-field projection** of the one-loop Ward insertion at coupling degree two about the massless action. It keeps every symmetrized plus derivative, with symbolic momenta and colour. For physical BRST cohomology require gauge anomaly cancellation. The algebraic comparison only uses the representation identity, Jacobi and invariance of the cubic tensors.

## 1. Reading a coefficient

The input is the ordered pair of $e^{\alpha\cdot\nabla}X$ and $e^{\beta\cdot\nabla}Y$. The slot names in [densities.json](densities.json) are the following.

| Input | Physical insertion | External code | Output symbol at momentum slot $j=0,1$ |
|---|---|---|---|
| `c` | ghost $c$ | `c` | `cc0`, `cc1` |
| `lb0`, `lb1` | $\bar\lambda_{\dot1},\bar\lambda_{\dot2}$ | `L` | $i p_{+\dot\alpha}c/2$ |
| `f` | curvature of [Stage 25](../stage25/model.py#L91-L129) with the dual term | `V` | `F0`, `F1` for the projected curvature |
| `phib:P` | $\bar\phi_I$ | `SbP` | `PB0`, `PB1` |
| `Psi:P` | $\hat\psi_+^I$ | `LP` | `PS0`, `PS1` |

The output list stores the letter **monomial** in the [fixed variable order](../stage26/chiral/ntaylor.py#L105-L112). Read the numeric suffix to recover the ordered slots, without a second odd exchange. The contraction sign is already included. The momenta $b,c$ occupy slots 0 and 1. Their plus components are `b1,b2,c1,c2`. `al1,al2,be1,be2` are the components of $\alpha,\beta$. `I` is $i$. The field slot distinguishes the ghost from the second momentum.

The network uses fixed names `A,B` at the inputs and `C,D` at the outputs. A dummy such as `x0` joins two slots. `F` is the structure tensor with the supplied gauge metric. `r,P` is the representation matrix with row in the representation and column in the dual. `Yb` is the symmetric conjugate interaction tensor of the engine. Restore one gauge coupling per structure tensor or representation vertex, and use the [source signs](../stage26/chiral/gcompare.py#L237-L244) $t=i\rho$, $\bar W^{IJK}=-\mathrm{Yb}^{IJK}$. A `BMHV` record separates `E` (the operator defect), `DS` (the rigid variation of the action), `DB` (the gauge variation of the action) and their Feynman mixing terms. `HK` is the heat-kernel prediction in these same slots. The common unit is $1/(16\pi^2)$.

For cell `T1` put $(U,V)=(b,c)$ and for `T2` put $(U,V)=(c,b)$. Integrate the sum of the indicated polynomials over $y_C,y_W\ge0$, $y_C+y_W\le1$, multiplying by
$$
 \exp\left(i\beta\cdot(b+c)
        +i(\alpha-\beta)\cdot\big(y_C U+y_W(b+c)\big)\right).
$$
Here $y_C,y_W$ are `yC,yW`. Take ordinary partial derivatives in $\alpha,\beta$ at zero for the desired input jets. The factorials come from these derivatives. The measure is $dy_C\,dy_W$.

For example, for $c,\mathfrak f$ in `T1` with the network `F(A,C,x0) F(B,D,x0)` and outputs `cc0,cc1`, the order-zero integral of `E` is $i(b_1c_2-b_2c_1)/4$. The integral of `E_mix` gives exactly the same. For $\bar\phi,\hat\psi_+$ all three nonzero network–cell entries are entirely `DB`. Removing that variation gives zero for the complete ordered pair. [endpoints.py](endpoints.py) checks these statements as polynomial identities.

## 2. Which terms enter

At one loop a connected one-particle irreducible graph with one insertion is a cycle, since each vertex has internal degree at least two and their average is two. Each valence-$p$ vertex supplies $p-2$ external fields. At total exterior valence two the excess is either $1+1$ or $2$. Choose each ordered pair of internal slots, both labelled external attachments, every position of the variation and every position of the mixing. The ordered expansion cancels the exponential factorial. The two orientations supply the factor $1/2$ of [the pole calculation](POLE.md#1-restriction-after-the-physical-wick-expansion).

The mixing is $\bar c\,\partial_M(i\Xi^T C_d\gamma^M\Lambda)$. It uses one antighost and supplies no ghost. An ordinary ghost interaction has one of each and no allowed output contains an antighost. Consequently the mixing multiplicity is at most the number of input ghosts plus one for `DB`, at most the number of input ghosts otherwise. The sum includes multiplicities two and three whenever allowed.

Three exclusions in the code follow before any colour reduction.

1. An order-two source has already supplied both external fields. Only bivalent insertions remain, so every denominator carries $\pm k$. With no other vertex a single propagator cannot have a logarithmic pole. With one mixing on an operator defect there is at most one input ghost because the defect needs a curvature. The mixing derivative and the gaugino numerator have positive total degree, while two denominators require degree zero. With the quadratic action defect the two lines are matter lines and no mixing can connect. Every term of that defect carries a derivative. This covers both second Duhamel terms and the product of two first Duhamel terms.
2. The ordinary four-vector vertex cannot absorb the gaugino from the curvature defect. A mixing only connects a ghost to a gaugino. The quadratic supersymmetry breaking contains matter. Thus a pure four-vector vertex also cannot join that breaking in the required cycle. The scalar seagull is retained.
3. A quartic action defect consumes the entire coupling degree. Its only other vertices are the order-zero source and possible bivalent mixings. Each of its vector slots is barred because both the linear source and external vectors are barred and the mixing has no vector. In the gauge variation the hatted sterile kinetic breaking is cubic. In the rigid variation the quartic terms are algebraic and contain one spinor. A hatted matrix in that variation requires a hatted vector, and a sterile spinor occurs only in the kinetic breaking. The remaining barred quartic sum vanishes by the four-dimensional variation of the covariant action. No spinor Fierz rearrangement of multiple dynamical spinors enters this quartic cancellation.

## 3. Two integration checks

After [angular projection](POLE.md#3-no-truncation-of-the-operator-exponential), all 184 nonzero summed prefactors have exponent independent of the Duhamel parameter. [endpoints.py](endpoints.py) verifies this also for each nonzero separate contribution. Group simplex coordinates $x_i$ with identical exponent. For a group $I$ with sum $y$ and nonnegative integer powers $a_i$, the fibre integral is
$$
 \int_{x_i\ge0}\delta\left(y-\sum_{\substack{i\in I\\\text{grouped lines}}}x_i\right)
       \prod_{i\in I}x_i^{a_i}\,dx_i
 =
 y^{|I|-1+\sum_{\substack{i\in I\\\text{grouped lines}}}a_i}
 \frac{\prod_{i\in I}a_i!}
 {(|I|-1+\sum_{\substack{i\in I\\\text{grouped lines}}}a_i)!}.
$$

The first comparison uses the [cell, edge and corner integration by parts](../stage26/chiral/ncell.py). For the second, let $A=i(\alpha-\beta)\cdot U$ and $R=i(\alpha-\beta)\cdot(b+c)$ be the two slopes. Direct integration gives
$$
 \begin{aligned}
 &\int_0^1dy_C\int_0^{1-y_C}dy_W\,
     y_C^i y_W^j e^{A y_C+R y_W}\\
 &\qquad=
 \partial_A^i\partial_R^j
 \left(\frac1{AR}+\frac{e^A}{A(A-R)}+\frac{e^R}{R(R-A)}\right).
 \end{aligned}
$$
The two cells share the constant and $e^R$ terms. The other two exponentials have slopes $i(\alpha-\beta)\cdot b$ and $i(\alpha-\beta)\cdot c$. Clear denominators after summing each exponential coefficient separately at fixed network and output monomial. The 24 coefficients from the eight non-pointwise entries all vanish. The original integral is entire, so the equalities extend to coincident slopes, zero momenta and $\alpha=\beta$.

## 4. Replay

From the repository root, with Python 3.13, NumPy and SymPy, run

```sh
python3 stage52/check.py
python3 stage52/compare.py --all "c f"
```

| Test | Result |
|---|---|
| [Primitive vertices](vertices.log) | 159 action and variation summands in the sterile builder. The original 26-family source list has 155 summands. |
| [Cartesian integration](angular.log) | 2,100 comparisons and a nonzero third-order control |
| [Original output list](legacy.log) | 510 part–channel cases. Both recorded JSON files reproduced from the action. |
| [All ordered channels](all.log) | 36 inputs times 25 outputs. 123,064 labelled contractions, including 18,976 extra mixing terms. Of these, 20,576 have five or six denominators. None of the latter survive the radial and tensor projection. |
| [Direct integration](endpoints.log) | 58 nonzero entries, 50 pointwise and eight integrated. All 24 spectator groups cancel in the complete channel run. |

The counts include zero diagrams before the colour and Clifford tests. The projected pole vanishes before integrating the nonzero finite terms. A source redefinition, an off-shell Ward matrix and a physical Noether charge require [the two separate transfers](../stage43/OPERATORS.md). The calculation uses the massless one-loop ring. It assigns no extra score for rerunning a row already credited.
