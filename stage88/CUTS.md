# What the active connections measure

[Covariant result](README.md) · [Source matrices](matrices.py) · [Marked paths](chains.py) · [Heat integral tests](check.py)

## 1. Open at the two differentiated slots

Use [the one-loop sourced identity](../stage82/CUT.md#2-open-the-ring-at-the-composite). The lower Ward insertion changes the internal BV line to $K_\varepsilon-K$. The primitive tangent acts on the actual Hessian of the composite at its tree background. A one-form contribution has either the short boundary $-R_t(\varepsilon)$, called `R`, or one difference $K_\varepsilon-K$, called `K`, and one one-form propagator $B_t$, called `B`. Write `P` for every other propagator. These letters denote numerator matrices in [Stage 45](../stage45/lines.py). Their scalar factors at momentum $q$ are respectively
$$
 \varepsilon e^{-\varepsilon q^2},\qquad
 e^{-\varepsilon q^2}-1,\qquad
 \int_\varepsilon^L\ell e^{-\ell q^2}d\ell,\qquad
 \int_\varepsilon^L e^{-\ell q^2}d\ell .
$$
The short tadpole has finite coefficient zero by homogeneity. The gauge step has no independent one-loop bulk contribution to its primitive one-form tangent.

At zero superpotential every bulk vertex with one acyclic and all other legs projected vanishes by [Stage 42 §2](../stage42/split/README.md#2-which-edges-can-meet). Thus the acyclic tree is zero. In Stage 23 coordinates the only nonzero background rows after bottom projection are
$$
 \mathfrak c,\quad
 \bar\lambda_{\dot\alpha}=\tfrac12\partial_{+\dot\alpha}\mathfrak c,\quad
 \lambda_-^\ddagger=\mathfrak b,\quad
 \bar\phi=\gamma,\quad
 \psi_+=\Psi/3,\quad
 \bar F^\ddagger=-i\sqrt2\,\Psi/3.
$$
Here $\Psi$ on the right is the retained value. Both quartic Hessians vanish since each would need two projected fields from $V^4$ or $V^2\bar\phi\phi$. Each remaining Hessian has one background slot. A connection $V_+$ has zero tree projection, but can be either of the two differentiated slots.

The split step cannot alter this coefficient. Indeed $A X'=0$ for the completed source $X$ since $A$ annihilates each linear completed end and $V_+$. Thus $G_A X'=0$ in [the one-loop split formula](../stage82/PUSH.md#2-the-subtracted-ring), including against an arbitrary order-one bulk. In the remaining unmarked ring, split diagrams equal retained ones by [the contraction test](../stage42/split/README.md#3-mixed-cycles-of-every-length), including the subtraction on open slots. Point reduction sets positive forms and minus derivatives to zero at tree order. In the [point contraction](../stage85/JETS.md#2-retained-projection) a free homotopy on such a derivative introduces a positive form and the nonlinear tree differential preserves total form degree. On the tree word the free homotopy vanishes, so the correction to point projection vanishes as well.

## 2. A finite termination argument at arbitrary coupling degree

The six possible ends are the linear parts of $\mathfrak c,\mathfrak f,\bar\phi,\Psi$ and $V_{+\dot0},V_{+\dot1}$. Extra plus derivatives multiply these rows by polynomials. Contract a chain of $n$ Hessians with successive line momenta $q,q-p_1,\ldots,q-p_1-\cdots-p_n$ in path order. The first line is outgoing from the insertion and the last incoming. For a vertex with incoming momentum $k$ and outgoing background momentum $p$, read the cubic tensor in the order $(-k,k-p,p)$, including the gauge-fermion shift. The field space has 24 vector and 16 matter BV coordinates. The matrix product is
$$
 L(q) E_0(q)\, I''(q;p_1)\, E_1(q-p_1)
       \cdots I''(q-p_1-\cdots-p_{n-1};p_n)\,
 E_n(q-p_1-\cdots-p_n)\,
 L(p_1+\cdots+p_n-q)^{\mathsf T},
$$
where $L$ here is the matrix of the six ends, $E_j$ the indicated line numerator. The [code](matrices.py) changes the four vector slots by the nonsingular soldering matrix there and their duals by its inverse transpose. The loop variables are the symbols of $\partial_{+\dot0},\partial_{+\dot1},\partial_{-\dot0},\partial_{-\dot1}$, namely
$$
 q_1+iq_4,\quad i q_2+q_3,\quad i q_2-q_3,\quad q_1-i q_4 .
$$

**Signs.** The literal ordering of the cubic component in the source is second, external, first. Moving the first to the front costs its parity sign since the cubic is even. To get adjacent edge pairs start with the two root slots and append all vertices in order. Move the second root slot past the internal pairs and each external past all subsequent internal pairs. If $N$ background slots are odd and the second root has parity $e$, the sign is $(-1)^{eN+N(N-1)/2}$, because the parity of each internal pair equals that of its external. The odd `K` is contracted before `B`. This gives one further minus when `B` precedes `K` in path order. No sign depends on a summed internal species.

**Colour.** The source component has $\operatorname{tr}([E_{01},E_{20}]E_{12})=-1$ for matrix units $E_{ij}$. Divide this component out. Every pure vertex has one bracket, and every matter vertex has a unique ordered representation action or its dual. To check that no different colour paths were combined, assign $+1$ to matter fields in the representation and duals of their conjugate fields, $-1$ to the opposite slots and $0$ to vector multiplet coordinates. Each edge pairs opposite charges, and each vertex has zero total charge. Starting at the fixed first root, **each following charge is forced** by the ordered background list. Charge zero always selects a vector slot. The two nonzero charges specify both the matter line and its orientation. Thus each product has one ordered tensor independent of internal components. In the test component the dual action is the commutator under trace duality, so it has exactly the stripped sign. This proves the use of the same scalar products for arbitrary matter, including real, pseudoreal and reducible representations, by keeping the dual slots distinct. No Jacobi or low-rank relation is used to obtain zeros.

**Termination.** At each position store the current coordinate and the two consumed bits. The allowed labels `P,K,B,R` consume respectively $0,1,2,3$ as bit masks. Disjoint masks can be joined, and a path must finish with mask $3$. Allow every nonzero entry of the Hessians and line matrices independently, ignoring cancellations across products. Start at the nonzero entries of $L E_0$. Compute the backward closure of the states which can use a final Hessian and $E_n L^{\mathsf T}$ to finish. Intersect each forward layer with this fixed closure. The successive sizes, starting before the first Hessian, are

| Gauge interval | first | second | third | fourth |
|---|---:|---:|---:|---:|
| standard to block diagonal | 31 | 18 | 6 | 0 |
| block diagonal to split | 0 | 0 | 0 | 0 |

The empty layer is absorbing, so $n\ge4$ is excluded at every derivative order. This is the loop in `Chain.reach`, with exact supports of the physical matrices. Multiplication with independent symbolic four-momenta for all remaining backgrounds gives 48, 86 and 16 nonzero rows for $n=1,2,3$. [The polynomial check](chains.py) tests each coefficient for independence of both minus loop components. For $n=2,3$ independence holds **after** summing the species, before scalar integration. Without it, unbounded incoming jet degree would invalidate the next step.

## 3. Why two or more Hessians cost zero

All Gaussian contractions of two plus momenta vanish by $(\sigma^\mu)_{+\dot\alpha}(\sigma_\mu)_{+\dot\beta}=0$. Substitute the Gaussian mean in every polynomial, including the two jets. At fixed external momenta the mean is a convex combination of the partial momentum sums and is bounded uniformly in the heat times. On a short boundary and $n\ge2$ ordinary times bound the last $n-2$ integrals by $L^{n-2}$. The remaining integral is at most a constant times
$$
 \varepsilon\int_\varepsilon^L\!\!\int_\varepsilon^L
 \frac{d\ell\,d\tau}{(\varepsilon+\ell+\tau)^2}
 =\varepsilon\log\frac{(2\varepsilon+L)^2}
                         {3\varepsilon(\varepsilon+2L)}
 \longrightarrow0 .
$$
For `K` with `B` the positive-time and zero-time integrals have the same limit pointwise. Both integrands are bounded by a constant times $\ell/(\ell+\tau)^2$ with $\ell$ the one-form time. Its integral over $[0,L]^2$ is $L\log 2$. Hence their difference tends to zero. This cancellation uses the **lower Ward subtraction**, including the subtraction for the operator.

## 4. Physical two-line responses

For $X(q),V^B_{+\dot\alpha}(r)$ at the insertion and output $X(p)$ put $r=p-q$. In this table $q_+,r_+$ denote the components $(\sigma^\mu)_{+\dot\alpha}q_\mu,(\sigma^\mu)_{+\dot\alpha}r_\mu$. Remove $2ig\kappa^{AB}\rho_A$ acting on $X$.

| $X$ | `RP` | `PR` | `KB` | `BK` |
|---|---:|---:|---:|---:|
| $\mathfrak c$ | $r_+$ | $q_+$ | $r_+$ | $q_+$ |
| $\mathfrak f$ | $0$ | $q_+$ | $r_+$ | $0$ |
| $\bar\phi$ | $r_+$ | $q_+$ | $r_+$ | $0$ |
| $\Psi$ | $0$ | $q_+$ | $r_+$ | $0$ |

Put $q_+=u p_+$ at the Gaussian mean. In units of $i p_+$ the `RP,KB` factors on $1/2<u<1$ are $1-u,u$, and `PR,BK` on $0<u<1/2$ give $u,1-u$. For example `BK` has $\ell\,d\ell/(\varepsilon+\ell)^2$ with $u=\varepsilon/(\varepsilon+\ell)$, giving $(1-u)du/u$ after reversal. Its numerator gives $u$. At zero cut time the one-form line has zero mean and the corresponding term vanishes. This gives the four weights of [the result](README.md#2-three-terms), since the first ghost derivative contributes another $u$.

For $V^A_{+\dot0},V^B_{+\dot1}$ remove $g\kappa^{AD}\kappa^{BE}f_{DEC}\mathfrak b^C$. Each of `RP` and `PR` gives $4i(1-t)$, and both double marks give zero. For example, in the changed basis the vector-vector Hessian of the $\mathfrak b$ background has entries $-1,+1$ in positions $(0,1),(1,0)$. The two rows of the `R` line on those columns are diagonal with entries $-2i,2$, and the `P` line has entries $2i(t-1),2(1-t)$. Thus the `RP` entry is $(-2i)(-1)2(1-t)$. The reversed dotted order gives the opposite sign. The two time intervals give the two halves of the uniform $u$ integral and $\int_0^1 4i(1-t)\,dt=2i$. This is the source of the new curvature, with neither an endpoint pole nor a coincident-displacement prescription.
