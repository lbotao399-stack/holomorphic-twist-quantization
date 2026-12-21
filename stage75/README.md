# Stage 75. All ordered three-letter inputs to the marked two-loop heat graphs

[Component amplitudes](symbols.json) · [Integrated coefficients](zero.json) · [Arbitrary jets](transport.py) · [Gaussian and subtractions](INTEGRAL.md) · [Eight columns](PERIODS.md) · [Verification](check.log)

## 1. Read one matrix entry

Use [Stage 31's seven planar diagrams](../stage31/twoloop/README.md#22-amplitudes-graphspy), one fixed inner face labelling, one adjoint chiral multiplet and the [Stage 23 vertices](../stage23/manuscript_cubic.py). The potentials are $y\operatorname{tr}(\phi^3)/3$ and $\bar y\operatorname{tr}(\bar\phi^3)/3$. In an ordered trace with the Stage 24 spectator, replace three consecutive linear letters by two ordered projected letters. The program uses `c,b,g,be` for $c,\mathfrak f,\bar\phi,\Psi$ respectively. The $g$ multiplying a vertex denotes the gauge coupling.

Compute the part of $u_{2,t}$ with one marked line, the cut contact and the lower dressings of these graphs. The two intervals are [those of Stage 45](../stage45/GAUGE.md#1-which-marked-lines-compute-transport). Every second-interval marked coefficient vanishes. This statement includes the antichiral cubic vertex. On the first interval each entry has the common determinant $\varepsilon(p_1,p_2)$ of the two outgoing plus columns, divided by $(16\pi^2)^2$. Each monomial has the additional factor
$$
 g^{p}\, y^j\,\bar y^k\, t^l(t-1)\,(\sqrt2)^m\,i^n,\qquad
 p+j+k=3,\quad l,m,n\in\{0,1\}.
$$
The six exponents in this order form `pref` in the files. Before extracting an ordinary Ward coefficient, remove the source sign in §3. The marked coefficient already has even parity.

The eight displayed columns multiply, in order, $1,\log2,\log3,\log5,\log7$ and the following three numbers. The names on the left are [program entries](reduce.py). The real dilogarithm is $\operatorname{Li}_2(x)=-\int_0^x \log(1-v)\,dv/v$.
$$
\begin{aligned}
 \mathtt{fan}&=\operatorname{Li}_2(-1/2)-\operatorname{Li}_2(-1/3),\\
 \mathtt{rail}&=\operatorname{Li}_2(-1/2)-\operatorname{Li}_2(-1)
        -\operatorname{Li}_2(-1/4)+\operatorname{Li}_2(-1/3),\\
 \mathtt{bubble}&=-\int_{1/3}^{1/2}\frac{dx}{x}
                  \log\frac{(1+x)^2}{x(2+x)} .
\end{aligned}
$$
[PERIODS](PERIODS.md) proves this span for **every polynomial** on the three incoming plus momenta. The proof does not require independence of these numbers.

For $(\mathfrak f,c,\bar\phi)\to(c,\bar\phi)$ with no derivatives, strip $ig^3(t-1)$ and the common determinant and loop factor.

| Diagram | $1$ | $\log 2$ | $\log 3$ | $\log 5$ | $\log 7$ | `fan` | `rail` | `bubble` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | $3/32$ | $207/16$ | $-5/16$ | $-85/16$ | 0 | 0 | 1 | 0 |
| 1 | 0 | $-4$ | $-4$ | 4 | 0 | 0 | 0 | 0 |
| 2 | $11/16$ | $151/8$ | $-7/2$ | $53/16$ | $-7$ | 0 | 0 | $-1$ |
| 3 | 0 | 2 | 2 | $-2$ | 0 | 0 | 0 | 0 |
| 4–6 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| Sum | $25/32$ | $477/16$ | $-93/16$ | 0 | $-7$ | 0 | 1 | $-1$ |

On $(\bar\phi,\bar\phi,\bar\phi)\to(c,c)$ the first-interval result stripped only of the determinant and loop factor is
$$
 g^2 y(t-1)
 \left[-\frac12+28\log2-20\log3
       +t\left(\frac13-21\log2+15\log3\right)\right].
$$
Integrating the generator from $0$ to $1$ replaces $t^l(t-1)$ by $-1/((l+1)(l+2))$. For the last example this gives $g^2y(7/36-(21/2)\log2+(15/2)\log3)$.

This calculation isolates a contribution to the infinitesimal **source map**. For the full map, include the bulk deformation, lower generators in path order, the sign of $\partial_t T=-u_tT$ and any prescribed finite local sources as in [Stage 45 §4](../stage45/GAUGE.md#4-endpoint-and-sign). The gauge-family operator differs from the physical charge. For $Q_n$ in ordinary dimensional regularization see [RESEARCH](../RESEARCH.md#2-order-of-operations).

## 2. Quartic check by integration

In diagram 3 take the input and output of the table. The only nonzero markings are `L0/L1` and `L3/L1`. For this computation label the momentum on line 2 by $b$ so the marked line 1 carries $p_1+p_2-q-b$. Use $q_0,q_1,b_0,b_1$ for the coordinates of the two incoming plus vectors in the outgoing basis. The two numerators are
$$
 q_0b_1-q_0-q_1b_0-b_1+1,\qquad
 -q_0b_1+q_0+q_1b_0-q_1 .
$$
At the [saddle in INTEGRAL §1](INTEGRAL.md) their values are $z(1-\rho)(1-u)$ and $(1-z)(1-\rho)(1-u)$. Here $x=1/(\tau_0+\tau_3)$, $z=x\tau_0$, $y=1/\tau_1$ in this **original** line labelling, $H=x+y$, $\rho=x/H$, $u=1/(1+H\tau_2)$. Times are in units of the short cutoff. At the contact the respective fraction $z$ or $1-z$ vanishes. At the short boundary the fraction is $x$. The marked time is $1/y$. Neither term has a logarithmic face. Each integral equals
$$
 \int_0^{1/2}dx\int_0^1dy\,\frac{x}{H^2}
 \int_0^{1/(1+H)}(1-u)\,du
 =
 \frac12\int_0^{1/2}\left(1-\frac{2x}{1+x}+\frac{x}{2+x}\right)dx
 =\log\frac65 .
$$
The quartic sum is $2\log(6/5)$. This corrects [Stage 36 §4](../stage36/ch7_1/README.md#4-two-loop-graphs) for the unrestricted words. For $E$ lines and $k$ covariances the marked two-loop weight rescales as $\varepsilon^{E-1+1-4-k}$. The four-line term has $k=0$. It has the same cutoff power as the five-line term with $k=1$. The three-curvature entry of Stage 74 is unchanged.

## 3. Component signs and the scope of the enumeration

Use the [positive exponential convention of Stage 45](../stage45/GAUGE.md), $K=-\Delta_{\rm legacy}$ and the Stage 23 `physical_propagator`. For even inputs, $K(I_1 I_2)$ on one cross pair gives the physical bracket. The free generator $M$ obeys $[M,\partial_P]=\Delta_\varepsilon-\Delta_L$. The [1,036-term check](../stage31/oneloop/out/check_conventions.json) fixes both signs. The quartic vertex itself is fixed by [the 528-term classical equation](../stage31/twoloop/out/cme_quartic.json), $M S_4+\{S_3,S_3\}/2=0$. Thus the vertices in the positive exponential are $+S_3,+S_4$ with the signs internal to their polynomials. Do not insert the additional `gr.sign` in [the legacy wrapper](../stage31/twoloop/graphs.py), which changes only the vertex count. Changing the exponential sign consistently also changes the sign of all uncut contractions. At fixed two-loop order the parity of the sum of the number of interaction vertices and the number of uncut lines is constant.

For each interaction vertex [all_words](all_words.py) multiplies the full ordered component monomial. A pair of slots brought to the left has the [graded sign of Stage 74](../stage74/README.md#2-component-calculation). Keep all open fields and the locations of the cut and one-form insertion. Equal locations mean $-R$. For distinct locations insert $P'$ with a minus sign when it acts before the odd cut. These are the signs with $dt$ on the left in [the component scan](../stage36/ch7_1/scan_marked.py). Position zero in a word is the first input. An odd word enters as $\eta\mathcal O$ with odd source $\eta$ on the left. Extracting the ordinary odd operation introduces $(-1)^{|\mathcal O|}$, since the ordinary cut crosses $\eta$. The two odd factors in $K P'$ cancel this source sign. $R$ is even. Divide by three for each output $\Psi$ as in [Stage 24](../stage24/q1_analyze.py#L33-L38).

On topologies 5 and 6 the projected quartic vertex with both outputs is zero. The other five topologies contribute. On each segment the 64 inputs, 16 possible outputs, 31 unmarked cut positions and 139 marked positions are exhausted by the sparse product. The actual nonzero data, including all explicit coupling powers, have the following sizes.

| Operation | Distinct input, output and prefactor rows | Nonzero components with a graph and placement | Rational row rank before integration |
|---|---:|---:|---:|
| Ordinary on either interval | 35 | 385 | 1 |
| Marked on interval 1 after removing $t-1$ | 155 | 2,332 | 83 |
| Marked on interval 2 | 0 | 0 | 0 |

The rank is computed on the joint array of diagrams, placements and momentum monomials. [catalog.py](catalog.py) stores each row as a linear combination of rows with distinct leading pivots. Decoding gives back every original polynomial. The identical unmarked symbol on both segments and its rank-one property hold before integration. In [zero.json](zero.json) each row contains the input, output, exponent list, total scalar, then the separate graph contributions. `Lp` means $\log p$, `Pi2` means $\pi^2$, `Di_j` means $\operatorname{Li}_2(i/j)$. The [rational enclosure](reduce.py) detects **135 nonzero rows** without incoming derivatives, **120** after integrating the gauge parameter and collecting equal prefactors. The bounds use the positive series for $2\operatorname{arctanh}((p-1)/(p+1))$ and $\operatorname{Li}_2(v)$ for $0<v<1$, bounding each tail by its first term divided by one minus the geometric ratio.

## 4. Run from the root

`0` and `1` select coordinates along $p_1,p_2$. A string for each slot multiplies its momentum by those components, and `-` leaves the slot unchanged. The program prints the omitted Fourier factor $i$ per derivative. To use arbitrary plus derivatives expand them in the two output momenta, then combine the returned coefficients. Expansion in the original momenta gives the polynomial continuation to dependent columns.

```sh
python3 -B stage75/transport.py b,c,g c,g
python3 -B stage75/transport.py g,g,g c,c --integrated --exact
python3 -B stage75/transport.py b,b,b b,b 1 0 -
python3 -B stage75/check.py
python3 -B stage75/check.py --graphs
```

The short check reads 800 earlier projections and [33 additional dense contractions](independent.jsonl). It recomputes the integrated table, compares both integration orders and evaluates every lower loop at fixed external momentum. The long check regenerates the symbolic contraction and runs the independent dense product from the original vertices. Both are sequential.
