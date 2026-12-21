# Stage 68. One antichiral potential in ordinary BMHV at every loop order

[Arm contractions](ARMS.md) · [Proper subgraphs and integral](FORESTS.md) · [All jet moments](../stage42/eft/PERIOD.md#4-exact-derivatives-of-every-order) · [Physical lift](../stage43/OPERATORS.md)

Use the [sterile chiral action](../stage26/chiral/smodel.py) in Lorenz–Feynman gauge at $d=4-2\epsilon$. Work about its massless quadratic part. Select the $(n+1)$-linear symbol of the Ward insertion $s_n$ at order $g^n$ and linear in an invariant homogeneous $\bar W$ of degree $K$. Use the [open pole and lower insertion](../stage62/FORESTS.md#1-take-the-pole-on-open-indices) with no further finite redefinition of the tested sources. All statements here are on the indicated physical spinor, ghost and scalar projection. The calculation starts with the ordinary vertices before the splitting used in [Stage 42](../stage42/eft/REDUCTION.md).

## 1. Ordered coefficient in Paper I

Take $n\ge1$, $K\ge3$. Of the $n+1$ tagged inputs let $h+1$ be $\widetilde\psi_+{}^I$ and $n-h$ be curvatures $\widetilde f_A$, with $0\le h\le\min(n,K-1)$. Test on $h$ ghosts $\mathfrak c^A$ and $K-1-h$ barred scalars $\bar\phi_I$. Use [the generators and completed fermion](../papers/I_dr_axiomatic/sections/s09_general.tex#L61-L70), $[t_A,t_B]=iC^U{}_{AB}t_U$.

Select one fermion at the centre. Start its tensor with
$$
 -i\sqrt2\,\partial^I\bar W,\qquad
 \partial^I=\frac{\partial}{\partial\bar\phi_I}.
$$
Attach the other $n$ inputs in disjoint ordered sequences to occurrences of $\bar\phi$ in this polynomial. Each occurrence takes at most one sequence. Count equal occurrences with multiplicity. Read each sequence from the centre outwards. With $g$ stripped, the only steps are

| Open letter | Input | Replacement |
|---|---|---|
| $\bar\phi_I$ | $\widetilde f_A$ | $-2i\,\bar\phi_J(t_A)^J{}_I$ |
| $\bar\phi_I$ | $\widetilde\psi_+{}^J$ | $-(t_A)^J{}_I\mathfrak c^A/\sqrt2$ |
| $\mathfrak c^U$ | $\widetilde f_A$ | $-2C^U{}_{AV}\mathfrak c^V$ |

Move the central fermion to the front and then order the inputs by sequence. Each interchange of odd entries gives $-1$. Read the outputs in the same sequence order. The sign is independent of the order of whole sequences after graded sorting. Leave unused scalars at the centre.

Give the unused legs total momentum $p_0$, each nonempty sequence $i$ length $\ell_i$ and outgoing tip momentum $p_i$. Use the [ordered fractions](../stage42/eft/PERIOD.md#1-the-variables). There is a single simplex in $\alpha$, and a separate simplex in $\beta_i$ on each arm with $\alpha_{i,j-1}\beta_{ij}>\alpha_{ij}\beta_{i,j-1}$ for $2\le j\le\ell_i$. The central momentum and arm momenta at the operator are
$$
 y_{AB}^{\rm red}=p_0+\sum_{\substack{i\\\mathrm{arms}}}\beta_{i0}p_i,\qquad
 q_{t_0}=\alpha_0 y_{AB}^{\rm red},\qquad
 q_{t_{ij}}=\alpha_{ij}y_{AB}^{\rm red}+\beta_{ij}p_i.
$$
Here $A,B$ in $y_{AB}^{\rm red}$ denote the two distinguished vertices. For the polynomial $P$ of plus derivatives in input order multiply the ordered tensor by
$$
 \frac{g^n}{(16\pi^2)^n}
 \int \alpha_0\,d^n\alpha
 \prod_{\substack{i\\\mathrm{arms}}}d^{\ell_i}\beta_i\
 P\big(iq_{t_0},(iq_{t_{ij}})_{ij}\big)
 \prod_{\substack{i\\\mathrm{arms}}}
 \left((y_{AB}^{\rm red})_{+\dot a}\,p_{i,+}{}^{\dot a}\right)^{\ell_i}.
$$
Each dotted contraction is internal to its determinant, $\varepsilon^{\dot+\dot-}=1$. Eliminate the zeroth coordinate of each simplex. For a jet coefficient replace each outgoing momentum by $-i$ times its derivative. There are exactly $2n$ more derivatives than on the inputs. A quadratic potential has one arm at most and no free central momentum if that arm is present. Its determinant vanishes. A linear potential has no available arm.

## 2. Phase

In [Stage 25](../stage25/model.py) the arm weights give $i^n$ after extracting the outward determinants, the conversion sites give $2^{-h/2}$, and the trace gives the negative of the central $i\sqrt2$. Use [the frame](../stage65/README.md#2-the-auxiliary-dual-and-the-change-of-frame) $a=(1-i)/\sqrt2$. Since $\bar F_{\rm I}=a^2\bar F_{25}$ and the action sign changes, $\bar W_{25}=a^2\bar W_{\rm I}$. Equivalently apply $a^{-1}s_{25}$ to $a^{-1}\widetilde\psi_{+,25}$ in the classical potential term. The differential, input fermions, output ghosts and potential give $a^{-h-2}(-a)^h a^2=(-1)^h$. Each curvature contributes $-2i$. Each of the $u$ gauge sites beyond a conversion reverses the alternating vertex on raising the outgoing index. The other $n-u$ vertices use $\rho_A=-it_A$. Thus
$$
 \frac{-i\sqrt2\,i^n}{2^{h/2}}(-1)^h(-2i)^{n-h}(-1)^u(-i)^{n-u}
 =-i\sqrt2\left(-\frac1{\sqrt2}\right)^h(-2i)^{n-h-u}(-2)^u .
$$
Independently, insert $\widetilde f=-4\mathfrak b$, $\widetilde\psi_+=i\sqrt2\,\beta$ into the [three Hessian steps](../stage42/eft/COEFFICIENTS.md#2-slot-algorithm). On a scalar the two rows are $-it_A$ before multiplying by $-4$ or $i\sqrt2$. On a ghost the row is $-C^U{}_{AV}$ before multiplying by $-4$. Each Fourier conversion and change of denominator contributes $-1/2$, giving the table.

## 3. Replay

Run `python3 stage68/check.py` at the root with NumPy and SymPy.

| Test | Saved output |
|---|---|
| [Ordinary action, auxiliary coefficient, both sterile placements](arms.py) and [branches with an excess ghost](exceptional.py) | [Local](arms.log), [exceptional](exceptional.log) |
| [Raw one-loop densities](one.py) | [20 separate entries, ten sums and 695 frame tests](one.log) |
| [All compositions and conversion positions](spider.py) | [Independent momenta on each arm through length three, 395 rational configurations through five loops](spider.log) |
| [Polarized inner covariances](residues.py) | [All ordered lengths, prefixes and intervals through seven loops](residues.log) |
| [Populate distinct occurrences, then compare with Hessians](words.py) | [440 monomials across five words, including adjoint quartic and abelian quintic](words.log) |

The last comparison uses the same scalar moments on both sides. For the [quartic jet example](../stage42/eft/COEFFICIENTS.md#4-quartic-example-with-one-abelian-factor) the Fourier coefficient in the displayed denominator is $-i/1728$. Returning to jets multiplies by $(-1)^3$. Replacing the three differentiated ghosts by their linear gaugino representatives multiplies by $(-2)^3$. This gives $-i/[27(32\pi^2)^3]$ after restoring the loop denominator and stripping $g^3\bar y$. Corrections to the representatives enter by the separate operator map.
