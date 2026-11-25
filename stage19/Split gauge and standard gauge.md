# The split gauge and the standard gauge: homotopy and explicit map

## 1. The path of gauges

All of these are gauge-fixing operators of the twisted physical complex $(\mathcal E,Q+\delta)$, with the same Laplacian $D=q^2$ and the same heat kernel:

$$\text{Lorenz–Feynman}\ \xrightarrow{\ \Psi_s\ }\ Q^{\rm GF}=G_0\ \xrightarrow{\ \text{leg 1}\ }\ Q^{\rm GF}_{\rm mid}\ \xrightarrow{\ \text{leg 2}\ }\ Q^{\rm GF}_{\rm split}=\iota\bar\partial^*p+Dh .$$

| piece of the path | what it is | where verified |
|---|---|---|
| $\Psi_s$ | the gauge fermions $\operatorname{tr}c'(\partial\!\cdot\!V+isD-\tfrac{1-s^2}2B')$, $s\in[0,1]$, from Lorenz–Feynman to $Q^{\rm GF}$ | paper, Proposition prop:gauge; `stage1/check_a.py` |
| leg 1, leg 2 | straight segments between anticommuting operators, $Q^{\rm GF}_{\rm mid}=\Pi Q^{\rm GF}\Pi+(1-\Pi)Q^{\rm GF}(1-\Pi)$ | paper, Lemma lem:gauges; `stage8/check_paths.py` (exact, symbolic in the momenta and in $t$) |

The check on legs 1 and 2: $G_t^2=0$, $[M,G_t]=q^2$, adjointness and homogeneity hold along both legs.

$Q^{\rm GF}=G_0$ is the gauge of Stages 11, 12 and 17 (the "standard gauge" of these notes); $Q^{\rm GF}_{\rm split}$ is the gauge of Stages 17 and 18.

## 2. The homotopy of quantizations

**Theorem (paper, Theorem thm:path).** A quantization in one gauge of the path lifts to a family over $\Omega^*([0,1])$, unique up to homotopy. Restriction to the endpoints is a weak equivalence of the simplicial sets of quantizations, and it is the identity on deformations and on obstruction classes.

The data of the family are explicit:

- **Family propagator** (Lemma lem:family): $P_t(\varepsilon,L)+dt\,P'_t(\varepsilon,L)$, with $P'_t=(Q^{\rm GF}_t\dot Q^{\rm GF}_t\otimes1)\int_\varepsilon^Ll\,K_l\,dl$.
- **Regularized homotopy formula** (Proposition prop:homotopy): an identity at finite $\varepsilon$ and $L$, checked on random data in `stage8/check_homotopy.py`.
- **Generator of the change of gauge** (eq. (marked)): $\partial_tZ_t[\varepsilon,L]=(Q+\hbar\Delta_L)\big(\hbar\,\partial_{P'_t}Z_t\big)+\hbar L\,\partial_{\dot K_L}Z_t+(\text{cutoff terms})$. It is the sum of the graphs with exactly one edge $P'_t$.
- **Finite corrections** at each order: $-\int_0^tO'_u\,du$, an explicit integral of the $dt$-component of the obstruction.

Not explicit: the closed form of the counterterm family $Z_{\varepsilon,t}$ along the path. It exists order by order (Theorem thm:path) but is not computed.

## 3. The map on local operators and on $Q_n$

The family with sources transports renormalized operators along the path. It gives $\Phi=1+O(\hbar)$ with
$$\hat s_{\rm split}=\Phi^{-1}\,\hat s_{\rm standard}\,\Phi .$$
$\Phi$ is generated, order by order, by the graphs with one $P'_t$ edge attached to the operator. It acts like any other change of scheme: Theorem thm:intertwine of the paper holds in every scheme, and Corollary cor:SP lists the scheme transformations whose effect on the transferred theory is exact. Hence:

- **What is equal in both gauges:** the cohomology of $\hat s$, the pages $E_r$ and the differentials $d_r$ (the loop order at which a class lifts), and the ring structure.
- **What differs:** the individual $Q_n$, by the conjugation $\Phi$.

So the bridge proved in the split gauge (Theorems B and C) gives $Q_n$ in the standard gauge as $\Phi\,(\text{split-gauge }Q_n)\,\Phi^{-1}$. Up to that explicit transport, this is the fan kernel through the dictionary.

## 4. Checks by graphs of the original theory

- **One loop, along the path** (`gauge_path_classes.py`). The triangles of the original theory (full 468-term vertices, cutoff, marked edge) were evaluated at five points of the path: $G_0$, the midpoint of leg 1, $Q^{\rm GF}_{\rm mid}$, the midpoint of leg 2, and $Q^{\rm GF}_{\rm split}$. For all 16 ordered pairs of letters the class of $Q_1$ is the same at every point, equals the holomorphic table, and has no $\log\tfrac32$.
- **One loop, two legs: the explicit map.** In the standard gauge the raw answers have up to 34 components and depend on the regulator. Stage 12 found them related to the table by
$$\text{raw}=\sigma\sigma\rho\rho(\text{raw})+Q^{\rm lin}\big(H_2\,\text{raw}\big),\qquad H_2=\tfrac12\big(h'_1+h'_2+\Pi_1h'_2+h'_1\Pi_2\big).$$
$H_2(\text{raw})$ is the explicit one-loop finite counterterm, i.e. the one-loop part of $\Phi$ on two-letter operators.
- **Gaugino letters in the standard gauge** (`stage17/standard_gauge.py`): one-loop classes equal to the holomorphic ones, 20 pairs, derivative order $\le2$.

## 5. Limits

- **Not evaluated beyond one loop:** $\Phi$ in closed form, $\Phi$ at two or more loops, and the counterterm family along the path. They are defined by explicit graph sums with one $P'_t$ edge, but none of those sums was computed beyond one loop.
- **Gauge independence of the invariants** is a theorem, not a computation. It was checked by graphs only at one loop, on the 16 pairs.
