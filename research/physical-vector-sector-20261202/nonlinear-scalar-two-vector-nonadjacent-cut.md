# Non-adjacent curvature-antifield cut and two-vector cycle census

Use the same pure semisimple \(\mathcal N=1\) multiplet, \(O=\Lambda^TC\Lambda/2\), chiral \(\xi\), and canonical unsplit standard gauge as the [adjacent curvature-antifield computation](nonlinear-scalar-two-vector-adjacent-curvature-cut.md). Let \(V_\mu^b(p),V_\nu^c(s),\Lambda^e(q)\) be generic exterior fields with \(r=p+s+q\). We compute the remaining **curvature** cut through \(O\) and give the particle-slot census for the complete primitive class-(a) set. The auxiliary numerical coefficients are not determined here.

## 1. Why the bulk-to-bulk cut is a class-(a) graph

In this graph both legs of \(O\) use ordinary Majorana covariances. One reaches a \(V\Lambda\Lambda\) vertex carrying \(V_\nu^c(s)\). Its second gaugino is the field end of \(K_L\), and the other end is the gaugino antifield of the rigid \(\Lambda^\ddagger\xi[V,V]\) vertex carrying \(V_\mu^b(p)\). Its internal vector goes to a second \(V\Lambda\Lambda\) vertex carrying the exterior gaugino, which joins the other ordinary source leg. Thus the cut is between two bulk vertices, but the cycle still passes through \(O\); it is not the graph in which \(O\) lies on a bridge and which is removed by the bulk QME. The latter distinction matters when applying the [Stage 29 decomposition](../../stage29/report/counterterm_independence.tex).

Write \(B=\bar\gamma_\mu,\ E=\bar\gamma_\nu\), and \(\mathcal C_{bce}=\operatorname{tr}_{\rm ad}(T^bT^cT^e)\). With \(b,\mu\) at the rigid vertex the remaining color contraction is the same open color chain \(\sum_{a,i,j}(T^b)^{ai}(T^c)^{aj}(T^i)^{je}=\mathcal C_{bce}\) as for the adjacent two-fermion cut. The opposite exterior assignment reverses the trace. Both ordinary vertices are distinguished, and the two placements at the antisymmetric quadratic source remove \(O\)'s \(1/2\).

## 2. Majorana sign and the off-shell graph

Let \(w\) be the ordinary vertex carrying \(V_\nu^c\), \(y\) the rigid vertex, \(z\) the terminal vertex carrying \(\Lambda^e\), and \(x\) the source. For the physical fermion kernel \(P_F\) and the skew action Hessian \(M_w=gCE T^c\) (including its exterior wave), use \(P_F^T=-P_F,\ M_w^T=-M_w\), where the first transpose includes the integration variables. At \(x\) the tree rooted in the field end \(\psi\) of the cut is \(U\psi=-P_F M_w\psi\); the tree \(R\theta\) from the antifield end \(\theta=\Lambda^\ddagger\) uses the ordinary vector edge and the terminal Majorana covariance. In the cross term \(O(U\psi+R\theta)\) the two fermionic positions give \(\psi^T U^T C R\theta\), since \(C^T=-C\), \(\psi\) and \(R\theta\) are odd, and \(U\) is even. The cut acting on \(\psi,\theta\) gives \(-\Delta_K\) with precisely the adjacent sign on this ordered monomial. The extra left factor is \(U^T C=-M_w P_F C\). In an oriented momentum \(k\) from \(x\) to \(w\), \(P_F(k)=-i\not k C^{-1}\) times the scalar covariance, so the inserted spin-color factor is \(+ig CE T^c\not k\), followed by the terminal fermion step \(+ig(\not k+\not r)\gamma_n T^i\). The transpose of the rigid spin factor through \(C\) is identical to the adjacent sign calculation. This fixes the ordered numerator with the exterior factor \(i\hbar g^3\mathcal C_{bce}\bar\xi(\cdot)\Lambda^e\) stripped:
\[
 N_{\rm int}(k)=\tfrac12\sum_n [B,\gamma_n]E\,\not k(\not k+\not r)\gamma_n .
\]
In particular \(E\) sits **before** both ordinary numerator slashes, not between them. In the direct-cut convention the cross bulk bracket has the compensating minus relative to a bracket at \(O\): the terminal ordinary action vertex now contributes a single Wick minus while \(O\) is inserted with positive weight. Differentiating the skew \(V\Lambda\Lambda\) bilinear cancels its \(1/2\) in that bulk bracket. The raw signed numerator is the same when \(K_L\) is replaced by \(K_\varepsilon-K_0\).

With plane waves \(e^{ip y+is w+iq z-ir x}\), the two ordinary fermion kernels have oriented phases \(e^{ik(w-x)}\) and \(e^{i(k+r)(x-z)}\). The ordinary vector and cut factors have phases \(e^{i(k+p+s)(z-y)}\), \(e^{i(k+s)(y-w)}\), respectively. Thus the ordered finite-scale integral is
\[
 \int \frac{d^4 k}{(2\pi)^4}\,
 N_{\rm int}(k)e^{-L(k+s)^2}P_{0,L}(k)
 P_{0,L}(k+p+s)P_{0,L}(k+r),\qquad
 P_{0,L}(u)=\int_0^L dt\,e^{-t u^2},
\]
minus the exchanged assignment. In particular the source momentum is not put to zero before defining the integral. The Gaussian mean for the ordered integral is \(-[t_2(p+s)+t_3r+Ls]/T\), \(T=t_1+t_2+t_3+L\), and its centered covariance is \(\delta_{ij}/(2T)\). This gives a nonsingular exact parameter representation before the Taylor projection.

In the zeroth UV jet \(\not k\not k=k^2 I\), and
\[
 \tfrac12\sum_n[B,\gamma_n]E\gamma_n=-BE-2\delta_{\mu\nu}I.
\]
The angular coefficient after exchange is therefore \(-1\) in units \(i\hbar g^3\mathcal C_{bce}\bar\xi[B,E]\Lambda^e/(4\pi)^2\). There are still three distinct ordinary profile factors, owing to the difference between a numerator identity and identifying two cutoff factors. The radial integrals are exactly \(C_L=\log(32/27)\), \(C_{\rm check}=\log(3/4)\), derived with the cutoff retained in the [adjacent graphs](nonlinear-scalar-two-vector-adjacent-curvature-cut.md). The three curvature cut coefficients are then \(1/2,9/4,-1\), or \(7/4\) in total before the radial factor. In particular retaining only cuts adjacent to \(O\) gives the wrong coefficient \(11/4\) even in this restricted curvature family.

## 3. Closed particle-slot census of primitive class-(a) cuts

Abbreviate \(A=\Lambda^\ddagger\xi VV,\ B_{\rm aux}=D^\ddagger\xi V\Lambda,\ F=V\Lambda\Lambda,\ Y=V^3,\ U=V^\ddagger Vc,\ G=\Lambda^\ddagger c\Lambda\). The free rigid quadratic terms are already in the commuting free differential and are not inserted as ordinary vertices. The pure one-rigid vertices at cubic order are \(A\) and \(B_{\rm aux}\); no rigid quartic in this pure vector action contributes. A primitive cycle with one valence-two source and exterior degree three therefore uses three cubics, or one cubic and one quartic. The latter cannot produce these designated endpoints and external fields. The seven cycle families below are counted up to reversal with \(O\) fixed. Each is to be evaluated with both assignments of the labeled exterior vectors where appropriate.

| Cycle in order, starting at \(O\) | Cut edge | Ordinary internal edges apart from \(O\)'s adjacency if cut |
|---|---|---|
| \(O,A,F,F\) | \(O-A\) | two fermions and a vector |
| \(O,A,Y,F\) | \(O-A\) | one fermion and two vectors |
| \(O,F,A,F\) | \(F-A\) from the \(F\) with exterior vector | two fermions and a vector |
| \(O,G,B_{\rm aux},F\) | \(O-G\) | two fermions and \(c-D^\ddagger\) |
| \(O,G,U,B_{\rm aux}\) | \(O-G\) | one fermion, \(c-V^\ddagger\), \(c-D^\ddagger\) |
| \(O,B_{\rm aux},G,F\) | \(G-F\) | two fermions and \(c-D^\ddagger\) |
| \(O,B_{\rm aux},U,F\) | \(U-F\) | two fermions and \(c-D^\ddagger\) |

The [slot replay](replay-two-vector-cut-census.js) checks the pure cubic/quartic vertex atlas and all ordinary mixed pairs at \(\sigma=1\), then requires exactly one canonical field–antifield edge. A row is a topology with allowed slot types, not a claim that its spin-color coefficient is nonzero. All three evaluated curvature rows include Bose exchange in their coefficients. The four \(B_{\rm aux}\) rows must still be evaluated, as must incoming and bulk matching before determining the renormalized physical differential.
