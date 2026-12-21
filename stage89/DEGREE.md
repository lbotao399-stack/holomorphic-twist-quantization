# Why a mass does not require an infinite graph list

[Additional responses](README.md) · [Exact support and weights](critical.py) · [Numerator check](table.py)

## 1. The full tree background

Use the tree equation $y=\pi^{\mathsf T}z+A I'(y)$ of [Stage 82](../stage82/PUSH.md#1-retain-the-external-tree) on the bottom external fields. With no potentials the background rows are [those of Stage 88](../stage88/CUTS.md#1-open-at-the-two-differentiated-slots). The chiral contact $A$ has the following possible pairs, including reversals:
$$
 (\psi_-,\phi^\ddagger),\qquad
 (F,\psi^{\ddagger+}),\qquad (F,\bar F).
$$
The $F,\bar F$ entry is $-1/3$. Insert the two potentials
$$
 F^I W_I+\psi_+^I\psi_-^J W_{IJ}
 +\bar F_I \bar W^I-\bar\psi_{\dot0 I}\bar\psi_{\dot1 J}\bar W^{IJ}
$$
in that order of spinor slots. At the bottom, variation in $\bar F$ gives $\bar W'(\gamma)$, hence $y_F=-\bar W'(\gamma)/3$. Variation in $\psi_-$ can also induce a $\phi^\ddagger$ proportional to $W''(0)\Psi$. Its sign will not be needed. The only extra backgrounds are these two. Indeed $W'(0)=0$, $\psi_-=0$, $\bar F=0$, and $\phi=0$. A force on $\phi$ has zero contact. The two extra rows in the gauge interactions occur in $\mathfrak c F F^\ddagger$ and $\mathfrak c\phi\phi^\ddagger$ with the appropriate representation action. They can leave forces on $F^\ddagger$ and $\phi$, both killed by $A$. This verifies the fixed point, unique order by order. The extra fields are invisible in the tree values of the input letters.

The nonzero Hessians beyond the four gauge ones are as follows. Slot orders in this table are internal first, then the background variables in the coefficient. In the antisymmetric spinor entries, reversing two odd internal slots changes the sign. Background tensors are stripped, and the unshown reverse entries follow from graded symmetry with the stripped Lie orientation included.

| Code | Representative internal pair | Coefficient or support |
|---|---|---|
| `M` | $\phi,F$ and $\psi_+,\psi_-$ | $W''(0)$ |
| `D` | $\bar\phi,\bar F$ and $\bar\psi_{\dot0},\bar\psi_{\dot1}$ | $\bar W''(\gamma)$ and $-\bar W''(\gamma)$ |
| `Y` | $\phi,\psi_-$ | $-W'''(0)\Psi/3$ |
| `Z` | $\phi,\phi$ | $W'''(0)y_F$ |
| `F` | $\mathfrak c,F^\ddagger$ | gauge action with $y_F$ |
| `A` | $\mathfrak c,\phi$ | gauge action with $y_{\phi^\ddagger}$ |

For `Y` the minus comes from moving $\psi_+$ through $\psi_-$. The barred derivatives beyond second would require $\bar F$ or a barred spinor, and fourth chiral derivatives would require $\psi_-$ or a factor of $\phi$. Thus the list is independent of the degrees of the potentials. The [component test](critical.py) constructs all six matrices from the polarized Stage 23 action. The `M` entries are also the coefficients obtained by freezing the undifferentiated scalar in the symmetric cubic tensor. On `M` allow an arbitrary momentum shift in the bound. At an actual mass vertex the shift is zero.

The representation-flow test of [Stage 88](../stage88/CUTS.md#2-a-finite-termination-argument-at-arbitrary-coupling-degree) still works: at a fixed potential matrix both incident representation types are fixed. A gauge Hessian has a fixed charge sum of its two internal ends. Thus fixing the first species and the ordered matrices forces the representation flow and its tensor at every later step. The proof does not replace the symmetric potential by a Lie bracket.

## 2. Transverse degree of the opened cut

Choose the loop variables
$$
 x=q_1+i q_4,\quad y=i q_2+q_3,\quad
 l=i q_2-q_3,\quad m=q_1-i q_4 .
$$
The first pair are the symbols of the plus derivatives. Call the polynomial degree in $l,m$ the transverse degree $d$. At total heat time $T$ the Gaussian covariance only pairs $x$ with $m$ and $y$ with $l$, with values $1/T,-1/T$. Therefore at most $d$ inverse powers of $T$ beyond the scalar $T^{-2}$ occur, **regardless of the number of incoming plus derivatives**. All Gaussian means are bounded at fixed external momenta. With $n$ Hessians the short boundary has $n$ integrated times and an explicit $\varepsilon$. Its worst small-time behavior is bounded by a constant times
$$
 \varepsilon\int_{n\varepsilon}^{nL}
                   \frac{S^{n-1}}{(S+\varepsilon)^{2+d}}\,dS .
$$
This tends to zero for $d<n-1$. For a cut difference with one form line, the weight of that line is at most $S$. The two terms have the same limit at fixed positive times, with integrable majorant proportional to $S^{n-2-d}$ in the same range of $d$. Hence a path can contribute only at
$$
                         d-n\ge-1 .                                   \tag{1}
$$
When equality holds, keep only the homogeneous term of degree $n-1$ in $l,m$ and contract every such variable. In particular no transverse external derivative can replace a transverse loop momentum in this term. The [triangle calculation](TRIANGLE.md) justifies the limit on the equality boundary, keeping the two cut times together.

## 3. A finite certificate for all path lengths

Use the two-bit states of [Stage 88](../stage88/CUTS.md#2-a-finite-termination-argument-at-arbitrary-coupling-degree). The initial score of each state is the transverse degree of the first incoming row times its line, after exact multiplication. A step uses a Hessian followed by a line. Its weight is the sum of their two transverse degrees minus one. The last step includes the last root in its line. These scores bound $d-n$ from above by polynomial degree subadditivity. They are valid for independent background momenta.

Assign the terminal state value zero and all other values $-\infty$. At each step replace the value at each state by the maximum of its old value and every outgoing weight plus the previous value at that edge's target. This update stabilizes. The fixed inequalities bound **every finite suffix** by induction, including traversals of the recurrent mass and barred Hessians. Retain a prefix only if its score plus that bound is at least $-1$. For identical position, root and ordered data keep the maximal score. The following integers are obtained directly in [the replay](check.log).

| Hessian number | Possible prefixes before it | Completed rows meeting the bound | With a potential after exact top-degree multiplication |
|---:|---:|---:|---:|
| 1 | 39 | 58 | 2 |
| 2 | 118 | 130 | 42 |
| 3 | 48 | 36 | 0 |
| 4 | 0 | 0 | 0 |

All completed rows in the bound have score exactly $-1$. The second gauge interval cannot finish even before applying the degree bound. This proves termination including all powers of the two superpotentials. In particular it discards the induced $\phi^\ddagger$ row independently of its coefficient. The 48 surviving gauge-only numerators are precisely those of [Stage 88](../stage88/CUTS.md#4-physical-two-line-responses).

**Uncompleted inputs.** Replacing the six insertion rows by all 40 elementary BV coordinates gives an upper bound of five Hessians on the first gauge interval and two on the second, with maximal $d-n$ respectively 1 and 0. This bound concerns the opened one-form cut on the same bottom tree with arbitrary additional plus derivatives. Such inputs can also require lower transverse terms and the [split response](../stage82/PUSH.md). The equality-case formula for completed ends does not evaluate those extra terms.
