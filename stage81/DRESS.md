# Physical quadratic vertex, external legs and the sign of the BV dual

[Physical action](../papers/III_twist_axiomatic/sections/s02_axioms.tex#L99-L128) · [Gauge fermion](../papers/II_costello_axiomatic/sections/s05_gauges.tex#L52-L80) · [Free component code](../stage22/homotopy-bridge-manuscript.py) · [Matrix check](lines.py)

## 1. Coordinates used in the calculation

Use the supersymmetry ghost of the selected chiral generator. In Paper III the exponent contains $-S/\hbar$. The Stage 23 heat code uses $+I/\hbar$ and the opposite ghost sign for $\mathfrak c$. To read a Paper III functional in that code, substitute
$$
 \mathfrak c_{\rm III}=-\mathfrak c_{23},\qquad
 \mathfrak c^\ddagger_{\rm III}=+\mathfrak c^\ddagger_{23},\qquad
 \varphi^\ddagger_{\rm III}=-\varphi^\ddagger_{23}
 \quad(\varphi\ne\mathfrak c)
$$
with all other fields unchanged. Use $I=-S_{\rm int}$ after substitution, including the same signed substitution on action counterterms. A test term $+\mathcal O J/\hbar$ in the exponent transforms by substitution alone. A test in the action carries its action sign.

The [Stage 22 sigma arrays used by Stage 23](../stage22/homotopy-bridge-manuscript.py#L22-L25) have time entries $-i\mathbf 1_2$ and those of Paper III have $+i\mathbf 1_2$. To compare component polynomials use
$$
 (q_1,q_2,q_3,q_4)_{23}=(-q_0,q_1,q_2,q_3)_{\rm III}
$$
and the same reflection on each Euclidean vector or covector slot, including $V_0$ and its dual. This is a change of component frame. Reflect the vector slots of the sigma tensors with it. Then both soldered momenta, $q^2$, the spin generators contracted with the curvature, and the gauge condition agree. The absolute Jacobian in the loop integral is one. Use the same orientation convention for any explicit volume tensor. [The component test](../stage83/vertices.py) checks both sigma tables.

Indeed the sign of every dual pair reverses. This changes $-\hbar\Delta_L$ to $+\hbar\Delta_L$ and $\{S,-\}$ to $\{-S,-\}$ in the new bracket. The field kinetic term $-\bar F_I F^I$ contributes $+\bar F_I F^I$, and $-i\sqrt2\,\psi_-^I\phi^\ddagger_I$ gives the same coefficient in $I$. The ghost variation of the gauge field changes from $-\nabla_\mu\mathfrak c$ to $+\nabla_\mu\mathfrak c$ and the quadratic ghost action changes sign. The gauge fermion $-\int\mathfrak c'_A(\partial^\mu V_\mu{}^A+iD^A)$ becomes the positive one in the dual shift. Flatten the graph by applying that linear canonical shift to the Hamiltonian, the sources and the differential together. The standard propagator then pairs only field coordinates. The representation action and the invariant contractions are spectators in these free manipulations.

## 2. Sum over the quadratic supersymmetry vertices

Let $M_0$ denote the free differential before adding the linear supersymmetry $\delta=M-M_0$. Write $I_\delta$ for its quadratic Hamiltonian. In the standard gauge $G_0$ of the [matrices](lines.py), the gauge-fermion term of $I_\delta$ vanishes by cancellation of the $V$ and $D$ variations. Thus each vertex has precisely one field and one dual. The identities
$$
 [M_0,G_0]=q^2,\quad [\delta,G_0]=0,\quad
 \delta^2=G_0^2=0,\quad [M_0,\delta G_0]=-q^2\delta
$$
use graded commutators. On coordinates put
$$
 \Xi_L=1+\mathcal D_{0,L}\delta G_0,\qquad
 \mathcal D_{\varepsilon,L}=\int_\varepsilon^L e^{-\ell q^2}d\ell .
$$
The inverse has the minus sign since $(\delta G_0)^2=0$. Extend by substitution. Then
$$
 M\Xi_L=\Xi_L(M_0+e^{-Lq^2}\delta).
$$
Here the exponential multiplies the symbol of the linear derivation. The shear preserves the BV pairing, and its extra term annihilates the standard Wick line in either slot. For instance the Stage 23 component is
$$
 \Xi_L\psi_+^I=\psi_+^I+i\sqrt2(1-e^{-Lq^2})\bar F^{\ddagger I}.
$$
Translating the dual back gives the minus sign of [Paper III](../papers/III_twist_axiomatic/sections/s04_twistmap.tex#L322-L344).

A quadratic insertion cannot contract with itself. Its single available field slot can only attach to one leg of another vertex. Its value on that leg $x$ is $-\mathcal D_{\varepsilon,L}\delta G_0 x$, from $-K(G_0 x,-)$ against the Hamiltonian. Two such quadratic vertices cannot form a nonzero line with one another by $\delta G_0\delta=0$. The disconnected quadratic vertices give the plain exponential. For $P$ the standard line and arbitrary remaining bare vertices $I^B$,
$$
\begin{aligned}
 \Xi_L\left(e^{-I_\delta/\hbar}e^{\hbar\partial_P}
                 e^{(I_\delta+I^B)/\hbar}\right)
 &=\Xi_L(1-\mathcal D_{\varepsilon,L}\delta G_0)
                     e^{\hbar\partial_P}e^{I^B/\hbar}\\
 &=\Xi_\varepsilon e^{\hbar\partial_P}e^{I^B/\hbar}.
\end{aligned}
$$
The parenthesized operator on the first line acts by substitution. The same identity holds at every source degree, including vacuum terms. At scale $L$ the removed quadratic Hamiltonian contributes $e^{-Lq^2}\delta$ to the differential, which gives the preceding intertwining equation.

## 3. Why no power divergence is lost

First renormalize the graphs of all the other vertices on all open slots. In a connected cluster containing one of the quadratic vertices its sole edge is a bridge carrying the remaining external momentum at that vertex. After proper subtractions the group without this leaf is regular. Attaching the leaf is a smooth Fourier multiplier on external tests with a distributional limit. For fixed $L$ all momentum derivatives are bounded by polynomials uniformly for $0<\varepsilon<L$. Thus the enlarged graph has no new ultraviolet subtraction. The same argument removes several leaves and also works with derivatives on the insertion. Equivalently the exact last line of §2 groups every leaf with every counterterm of its remaining graph.

On this **subtracted** coefficient $\Xi_\varepsilon$ tends to the identity on smooth external arguments. In particular for each Laurent term $\varepsilon^{-m}\log^j\varepsilon$ from a divergent graph, the entire external substitution multiplies its opposite from the subtraction. This cancels terms from the $\varepsilon^m$ Taylor coefficient as well as all lower powers. The assertion is valid for power divergences of arbitrary order. It is not a rule for replacing a short-time multiplier on an internal loop. Hence the local dressing in the common minimal prescription is the identity. Independent finite choices use the local comparison of [Stage 43 §2](../stage43/SOURCES.md#2-local-master-field-from-separated-tests) on the complete source series.

The physical input to the two [gauge intervals](../stage45/GAUGE.md#1-which-marked-lines-compute-transport) is now the standard interaction with $M$ as free differential. The identity uses the standard endpoint with vanishing quadratic mixing, not an arbitrary gauge fermion.
