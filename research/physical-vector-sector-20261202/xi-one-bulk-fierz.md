# Bulk BMHV Fierz defect on the off-shell scalar Majorana-source row

Pin e1c7e80a07d7620ff426bcb99c7ec892fd3d6e14 and draft PR #2 (original \(O=\frac12\Lambda^T C_d\Lambda\)). Positive Clifford and \(e^{-S_d/\hbar}\). All external momenta \(p,q\) and spin components are physical and off shell, with \(p^2,q^2,(p+q)^2>0\). Read the coefficient of \(V_\mu^b(p)\Lambda^D(q)\) in the connected bridgeless bulk term. Let the defect insertion carry \(\Delta_\xi=\frac{ig}{2} f_{ABC}(\Lambda^{AT}C_d\gamma^M\Lambda^C)(\bar\xi\gamma_M\Lambda^B)\) as in the pinned \( \Delta_0 \) first line. The actual Ward insertion is \(-\Delta_\xi O/\hbar\); the sign is accounted for separately below.

Only the ordinary cubic gaugino–gluon vertex can supply \(V\), with the outgoing \(\Lambda\) supplied by the defect. If \(\Lambda\) is supplied by \(O\) or the ordinary vertex, that vertex has one internal edge, a bridge, and does not belong to this local one-loop graph. Thus the surviving graph is a three-gaugino-edge triangle.

Put the external odd \(\Lambda^D_k\) last. The coefficient of the remaining quadratic \( \frac12\psi^r_i (A_\Delta)_{ri,sj}\psi^s_j \) is
\[
 (A_\Delta)_{ri,sj}=-ig f_{Drs}K_{ijk},\qquad
 K_{ijk}=\sum_M \left[(C_d\gamma^M)_{ij}(\bar\xi\gamma_M)_k
 +(C_d\gamma^M)_{jk}(\bar\xi\gamma_M)_i
 +(C_d\gamma^M)_{ik}(\bar\xi\gamma_M)_j\right].
\]
Indeed the external choice in the \(A,C,B\) ordered defect contributes the same overall minus in each of its three placements when ordered as two internal fermions and an exterior fermion, after the corresponding permutation in \(f_{ABC}\). The original quadratic source has \(A_O=C_d\otimes I\); the ordinary action vertex has \(A_V=-g(C_d\bar\gamma_\mu)\otimes T^b\) in Wick expansion. In the pinned basis \((\nabla Q)^a=\partial Q^a-g f_{ab c}V^b Q^c\), so \(T^D_{rs}=f_{Drs}\).

The connected coefficient of three distinct quadratic insertions in the Gaussian is \(-\operatorname{Tr}(P A_OP A_VP A_\Delta)\). To see this, expand \(\tfrac12\operatorname{Tr}\log(I-P\sum_j t_j A_j)\); the two cyclic orientations agree by transposition, as both \(P\) and each \(A_j\) are antisymmetric in the full field-and-vertex indices. The coefficient is equally the explicit three-edge Wick sum. With \(P(k)=-i\not k C_d^{-1}/k^2\), the phases in one orientation multiply to \((-i)^3(-g)(-ig)=-g^2\), which cancels the Wick minus. The color trace is \(\operatorname{tr}_{\rm ad}(T^bT^D)\).

In the trace read \(P(z,x)A_O(x)P(x,y)A_V(y)P(y,z)A_\Delta(z)\), where \(x,y,z\) are the source, ordinary vertex, and defect. With Fourier convention \(P(x,y)=\int e^{ik(x-y)}P(k)\) and external waves \(e^{ipy},e^{iqz}\), define \(r=\ell-p-q,\ s=\ell,\ t=\ell-p\) for the three momenta respectively. Set \(W=\not r\not s\bar\gamma_\mu\not t\) and let \(\operatorname{rev} W\) reverse these four Clifford factors. The first of the three terms in \(K\) contracts to \(\operatorname{tr}(W\gamma^M)=0\). For the other two, use \((WC_d^{-1})^T=-(\operatorname{rev} W)C_d^{-1}\) to get the exact \(d\)-dimensional spin row
\[
 \bar\xi \sum_M\gamma_M(W-\operatorname{rev}W)\gamma^M
  =(d-4)\bar\xi(W-\operatorname{rev}W).
\]
Reversal is \(+,-,+\) on Clifford grades \(0,2,4\), so the difference is purely grade two; its Clifford sandwich is \(d-4\), not \(d-2\). This shows why the four-dimensional Fierz cancellation does *not* make the integrated graph vanish.

Using the three-denominator simplex and centering the Gaussian, write \(r=K+A_r,\ s=K+A_s,\ t=K+A_t\). The pole term of \(W-\operatorname{rev} W\) at \(d=4\) comes only from two \(K\)'s: its angular average is
\[
 \frac{K^2}{4}[\bar\gamma_\mu,2\not A_r+4\not A_t].
\]
Indeed the \(A_r\) placement has \(\sum_\alpha\gamma^\alpha\bar\gamma_\mu\gamma_\alpha=-2\bar\gamma_\mu\); the middle placement's sandwich reduces to a scalar and cancels in the reversal difference; the \(A_t\) placement gives \(4\bar\gamma_\mu\not A_t\) before reversal. The simplex averages are \(A_r=-p/3-2q/3\), \(A_t=-p/3+q/3\), so the residue is \(-[\bar\gamma_\mu,\not p]/(2(4\pi)^2\epsilon)\). Here the \(\Gamma(3)\) denominator prefactor times simplex volume is \(2\cdot\frac12=1\). The \(K^3\) and \(K\) terms integrate to zero by oddness and the constant term is UV finite and IR integrable at the distinct massless centers. Terms with an extra \(d-4\) in the angular average are killed. Multiplying by \(d-4=-2\epsilon\), the raw \(\Delta_\xi O\) connected triangle, with its ordinary cubic vertex and common loop order stripped, is
\[
 \frac{g^2\operatorname{tr}_{\rm ad}(T^b T^D)}{(4\pi)^2}
       \bar\xi[\bar\gamma_\mu,\not p]\Lambda^D .
\]
The contribution to the Ward extraction is its **negative** because of \(-\Delta_\xi O/\hbar\). It is transverse in \(p\), is nonzero for nonabelian color with independent polarizations and physical spinor coefficients, and contains no \(q\) term. It is an off-shell matrix element, not a physical class claim.

Independent exact checks: integer Clifford replay covered 5,648 words in dimensions 4, 6, and 8, all four vector components of the averaged residue with independent \(p,q\), and a direct six-variable Pfaffian triangle Wick sign with value \(96\) versus both oriented traces \(-96\).

Run `node replay-bulk-and-sum.js` for exact basis coefficients of the Gaussian residue and the aggregate Ward tensor.
