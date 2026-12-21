# Stage 59. Off-shell BMHV insertions and the superpotential-dependent source map

[Component graphs](#1-external-components) · [Wess–Zumino theory](WZ.md) · [Gauge and curvature terms](GAUGE.md) · [All-order physical transfer](TRANSFER.md) · [One command](#4-rerun)

Work with the [Stage 25 matrices](../stage25/conventions.py), the [sterile action](../stage26/chiral/smodel.py), weight $e^{S/\hbar}$, $d=4-2\epsilon$, $\nabla=\partial+gV^A\rho_A$. For the rigid charge use $\xi^- = 1$, $\xi^+=0$. The matter vertices in the engine are
$$
 F^I\partial_I W+\psi_+^I\psi_-^J\partial_I\partial_J W
 +\bar F_I\partial^I\bar W-\bar\psi_{\dot1 I}\bar\psi_{\dot2 J}\partial^I\partial^J\bar W .
$$
Here $\partial_I$ differentiates in $\phi^I$ and $\partial^I$ in $\bar\phi_I$. In the cubic case the third derivatives are the tensors `Y` and `Yb`. Keep these signs through the calculation. The [historical comparison](../stage26/chiral/README.md#superpotential-convention) takes the negative of `Yb` for its manuscript tensor. Use the signs of the actual source before converting a coefficient.

## 1. External components

[sector.py](sector.py) takes the 36 ordered inputs of [Stage 52](../stage52/README.md) at one loop and coupling degree two. The two output slots independently take
$$
 c,\quad V_\mu,\quad\Lambda,\quad\bar\phi,\quad\Psi,\quad
 \phi,\quad F,\quad\bar F,\quad D,\quad\bar c .
$$
$\Lambda,\Psi$ are the four-component gaugino and physical matter spinor. This is the gauge-fixed field projection. There are no external antifields, sterile fermions or hatted vectors. Take independent four-dimensional momenta on the two outputs. No equations of motion are used. Each mixing consumes one ghost. With external antighosts its upper bound is the available ghost count plus two. The restriction on the order-two source and quartic gauge vertices is [Stage 52 §2](../stage52/README.md#2-which-terms-enter). An external antighost cannot change the barred vector requirement in the excluded quartic term. At order two in a source, any antighost left on a mixing would make it internally univalent.

With $n$ denominator lines and $r$ hatted loop momenta, let $v_1,v_2$ be the powers of $k_{-\dot1}, k_{-\dot2}$ in the unshifted numerator. Each minus can pair with at most one plus after centering. The arbitrary input jets contain only plus components. The [radial integral](../stage52/POLE.md#2-radial-equation) with $j$ pairs therefore gives the necessary condition
$$
 2n-4\ \le\ 2j\ \le\ 2(v_1+v_2)+r .
$$
[spin.py](spin.py) retains **both inequalities**, the minus components in the propagators, all four vector and spinor components, and all orders zero and one in the hat dimension. An extra power of that dimension cannot contribute through a simple pole. Before summing distinct diagrams the [100,400 eligible monomials](sector.log) all saturate the bound, contain no external minus momentum and leave only the Stage 52 polarizations or $F$. Hence no power of the shifted momentum square can contribute, even off the null plane. The projected polynomial comparison is before the gaugino and curvature substitutions.

| Quantity | Count |
|---|---:|
| Ordered input and output species tests | 3,600 |
| Labelled contractions before Clifford and colour tests | 182,184 |
| Contractions with an external antighost | 25,952 |
| Nonzero numerator polynomials exactly equal to Stage 52 on its output list | 1,320 |
| Pole groups, including 88 with an auxiliary | 432 |
| Nonzero summed poles | 0 |
| Additional finite auxiliary signatures, before orientation pairing | 16 |

## 2. The extra rows

Use $\alpha,\beta$ for the two input positions on the plus plane, with $\bar\phi$ at $\alpha$. Put $x_j=\beta+t_j(\alpha-\beta)$ in the ordered domain $1>t_1>t_2>0$. All positions stand for formal Taylor series. With $Y_{IKM}=\partial_I\partial_K\partial_M W$ and $\bar Y^{JLM}=\partial^J\partial^L\partial^M\bar W$ constant, the two off-shell terms are
$$
\begin{aligned}
s_1(\bar\phi_I(\alpha)\psi_+^J(\beta))\big|_{F\bar\phi}
 &=\frac{-i\sqrt2}{16\pi^2}\int_0^1dt_1\int_0^{t_1}dt_2\,
 Y_{IKM}F^K(x_1)\bar Y^{JLM}\bar\phi_L(x_2),\\
s_1(\bar\phi_I(\alpha)\mathfrak f_A(\beta))\big|_{F\psi}
 &=\frac{\sqrt2 g}{16\pi^2}\int_0^1dt_1\int_0^{t_1}dt_2\,
 Y_{IKM}F^K(x_1)(\rho_A)^M{}_L\psi_+^L(x_2).
\end{aligned}
$$
The second input uses the curvature with its [dual term](../stage25/model.py#L88-L116). The first row comes from the rigid action breaking, the second from the operator defect. The input order reverses without a sign since the scalar is even. Each of two input orders and two labelled output assignments has two orientations per row. The intermediate simplex node in the first orientation is the $F$ momentum. In the reverse it is the other momentum and the root momentum is complemented. Reversing the simplex coordinates brings both to $x_1,x_2$. Each orientation carries $1/2$. Interchanging the labels of distinct exterior species is a separate evaluation. At $\alpha=\beta$ the remaining integral is $1/2$.

The physical question involves the auxiliary equation, the three-field variation and the variation of the restoring action. [WZ](WZ.md) and [GAUGE](GAUGE.md) compute them. In the indicated pure-matter coefficients the resulting correction is a commutator. A finite operator change removes it. This explains how a nonzero $Y$-dependent off-shell row coexists with the projected two-letter calculation.

## 3. Historical derivative table

The [Stage 36 driver](../stage36/ch3_2_3_5/run_deriv.py) specifies twelve derivative pairs. The [recorded table](../stage36/ch3_2_3_5/out/deriv_offshell.json) ends at seven. [jets.py](jets.py) recomputes them using the complete physical numerator above and the Stage 36 vertices. For the denominator shifts $0,p,p+q$ with multiplicities $d_0,m,d_s$, group the simplex coordinates on $p$ and $p+q$ into $u,v$. For nonnegative integers $i,j$ the measure gives
$$
 \int u^i v^j\,dx=
 \frac{(m+i-1)!(d_s+j-1)!}
 {(m-1)!(d_s-1)!(d_0+m+d_s+i+j-1)!}.
$$
For $m=0$, $i>0$ gives zero and $i=0$ omits the $m$ ratio. The other orientation uses $q$ for the intermediate shift. Differentiate the plus numerator including the input momentum powers as in [the angular calculation](../stage52/POLE.md#3-no-truncation-of-the-operator-exponential), then put the residual loop momentum equal to $-up-v(p+q)$. [All 576 graph entries](deriv_offshell.json) are exact, with colour and attachment labels. [The 336 archived entries](jets.log) agree individually.

## 4. Rerun

From this folder in Python 3.13 with NumPy and SymPy, run

```sh
python3 check.py
python3 jets.py --pattern 001 -
python3 sector.py 'phib:P Psi:P'
```

The first command checks every logged result and both derivative tables. The second differentiates the first input twice in component 0 and once in component 1. A dash denotes no derivatives. [source_map.py](source_map.py) checks the source identity with independent interior position labels in three models. The quintic tests are algebraic tests of the formula. The arbitrary-polynomial proof for ungauged matter is [here](TRANSFER.md). The gauged graph tests below use cubic vertices. No manuscript or score change.
