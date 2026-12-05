# Barred Majorana BMHV basis for the two-vector outgoing descendant

Take the pure semisimple \(\mathcal N=1\) SYM row with insertion \(O=\Lambda^TC\Lambda/2\) and exterior fields \(\xi V_\mu^b(p)V_\nu^c(s)\Lambda^d(q)\). Use the chiral standard gauge and the phases of the [cubic](nonlinear-scalar-two-vector-cubic-descendant.md) and [bilinear](nonlinear-scalar-two-vector-bilinear-descendant.md) calculations. All exterior momenta are physical, generic and off shell before the zeroth UV Taylor subtraction. Write \(B=\bar\gamma_\mu\), \(E=\bar\gamma_\nu\), \(\mathcal C_{bcd}=\operatorname{tr}_{\rm ad}(T^bT^cT^d)\), with \((T^b)^{ae}=-f_{abe}\). Strip \(i\hbar g^3\mathcal C_{bcd}\bar\xi[B,E]\Lambda^d/(4\pi)^2\).

Let \(d=4-2\eta\), \(h=d-4\), and \(K=H_2\) where \(H_n=\gamma_E+1+\log n\). Here \(h\) is evanescent dimension, not a cutoff profile. Convert **only** the marked source curvature to barred BMHV, leaving its \(D\Lambda\) term, propagators and all ordinary vertices unchanged. In particular the barred source does not mean replacing the angular denominator \(d\) by \(4\) or projecting internal fermion propagators.

## Per-graph conversion before radial integration

The column \(\Delta U\) subtracts the barred numerator from the full numerator in the normalized logarithmic angular jet. All entries separately vanish at \(d=4\); only the pole of the common radial integral contributes to their finite conversion. The last column is \(\lim_{\eta\to0}\Delta U(4-2\eta)/\eta\).

| Curvature mark and ordinary family | \(\Delta U\) | Full minus barred, finite |
|---|---:|---:|
| Cubic: two fermion edges | \(h(d-2)/d\) | \(-1\) |
| Cubic: vector–fermion companion | \(3h/d\) | \(-3/2\) |
| Cubic: two \(V^3\) vertices | \(0\) | \(0\) |
| Cubic: quartic vector bubble | \(0\) | \(0\) |
| Bilinear: both exterior vectors on gaugino path | \(h(3-d)/d\) | \(1/2\) |
| Bilinear: one on either path | \(-3h/d\) | \(3/2\) |
| Bilinear: both on vector path | \(-h/d\) | \(1/2\) |
| Bilinear: quartic on vector path | \(3h/d\) | \(-3/2\) |
| **Sum** | **\(3h/d\)** | **\(-3/2\)** |

For the cubic mark with one exterior vector on the source, the omitted source index \(n\) is hatted. In the two-fermion graph \(\langle AEA\rangle/u=(2-d)E/d\), where \(A=\gamma\cdot\ell,\ u=\ell^2\). For each hatted \(n\), the source spin contraction \([B,\gamma_n]E\gamma_n/2=-BE\); Bose exchange converts \(BE\) to \([B,E]\) with the antisymmetric trace. In the mixed companion the first two three-vector contractions give respectively \(2h/d\) and \(h/d\) *after* the relative Wick minus: use \(\gamma_n E\gamma_n=-E\) in the first and \(\langle \ell_n A\rangle=u\gamma_n/d\) in the second. The third pins \(n=\nu\), so does not change. With the exterior gaugino at the source, each surviving Lorentz contraction of the source antisymmetric tensor fixes both indices to \(\mu,\nu\); terms contracting those indices with a symmetric tensor vanish. That covers the two remaining cubic families.

For the bilinear mark the omitted spin factor followed by the first slash is
\[
 J_n=\tfrac12\big([A,\gamma_n]-\mathbf 1_{n\ {\rm barred}}[\bar A,\gamma_n]\big) A
 = \begin{cases}
 \ell_n A-u\gamma_n & n\text{ hatted},\\
 -\gamma_n\hat A A & n\text{ barred}.
 \end{cases}
\]
Consequently \(\sum_n\ell_n J_n=0\), \(\langle J_\mu\rangle=-uhB/d\), and \(J_\mu A=-uB\hat A\). These are identities for the *missing curvature* only, not changes to the mixed \(DV\) edge.

* In the two-gaugino-path insertion the ordered numerator with the signed color and phase is \(-\sum_n J_n B A E A\gamma_n\). After exchange, the barred-index sum wraps the remaining rank-two coefficient by \(\sum_{n\ {\rm barred}}\gamma_n(\cdot)\gamma_n\), which kills it. For each hatted \(n\), the \(-u\gamma_n\) part gives \((2-d)/d\); the \(\ell_n A\) part gives \(1/d\) from the three fourth-moment Clifford coefficients \((2-d),(d-6),(2-d)\), summing to \(-(d+2)\) before the Wick sign.
* In the mixed insertion the ordered numerator is \(\sum_{n,m}J_n E A\gamma_m W^\mu_{nm}\), with \(W^\mu_{nm}=-2\ell_\mu\delta_{nm}+\ell_n\delta_{m\mu}+\delta_{n\mu}\ell_m\). The central term vanishes by \(\sum_n\ell_nJ_n=0\); the other two are \(-2h/d\) and \(-h/d\) after exchange.
* In the two-three-vector insertion the exchange leaves \(u(J_\mu E-J_\nu B)+(\ell_\nu J_\mu-\ell_\mu J_\nu)A\), after the contractions with \(\ell_n J_n\) have been discarded. The second term averages to zero by barred–hatted orthogonality. The first gives \(-h/d\). In the quartic insertion the three already differentiated color/Lorentz partitions give \(-3(J_\mu E-J_\nu B)\) in the exchange-included normalization. With only two powers of loop momentum left its average is \(3h/d\) in the normalized angular coefficient.

The [integer-Clifford control](verify-nonlinear-barred-source.js) evaluates six nontrivial rows in \(d=4,\ldots,10\) with integer weights. The quartic-in-momentum angular calculation sums the values at \(e_i\), \(e_i+e_j\) and \(e_i-e_j\) with respective weights \(4-d,1/2,1/2\), then divides by \(d(d+2)\). Multiply a degree-two angular numerator by \(u\) before this common check. The two zero rows follow directly from the physical source-index contractions above. The analytic expressions, rather than a fit in integer dimension, are used at \(d=4-2\eta\).

## Output to use in source sewing

The common pole residue of the outgoing sum remains \(2\), and the finite-scale heat jet is unchanged. In the stripped units at \(L=\infty\),
\[
 \text{HK}-\text{barred DR}
 = 3H_4-\tfrac{13}{2}H_3+\tfrac32 K-\tfrac32 .
\]
It enters with a **minus** sign in the outgoing term of the source commutator. Equivalently retain the full ordinary output and account for the conversion in the direct marked evanescent subtotal. Do not use both. Neither representation contains the independent bulk evanescent breaking, the incoming source map, the dressed heat cuts, or finite nonlinear Ward restoration. This is not \(s_1O\) in isolation.
