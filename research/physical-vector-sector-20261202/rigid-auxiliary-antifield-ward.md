# Auxiliary-antifield graphs and the quadratic rigid \(D\Lambda\) Ward projection

Pure SYM at one loop, order \(\xi g^2\), with \(p^2>0\) and in the common standard gauge \(\sigma=1\). Work in source-free shifted 1PI coordinates **with \(B'\) retained**, not at finite flow scale. The chiral ghost satisfies \(\bar\xi\gamma_5=\bar\xi\). Let \(K=\gamma_E+1+\log2\), \(\mathfrak c=g^2 C_A/(4\pi)^2\), \(P=\not p\), and let \(\delta\) denote heat minus BMHV with the subtractions used in the preceding calculations. The tree auxiliary transformation is \(s_\xi D(p)=i\bar\xi P\Lambda(p)\). A left-ordered action term \(D^\ddagger(-p)\theta(p)\) with \(\theta\) odd contributes \(-\theta\) to the transformation of \(D\), as in the [linear BRST sign convention](linear-brst-finite-restoration.md).

## 1. Two ordinary exterior \(D^\ddagger\) graphs

Use \(T^b\) defined by the adjoint connection and \(\sum_b T^bT^b=-C_A I\). At the rigid auxiliary vertex the left-ordered term is \(-gD^\ddagger T^b V_M^b\bar\xi\gamma^M\Lambda\).

1. **Vector and gaugino.** The rigid auxiliary vertex supplies the exterior \(D^\ddagger\) and an ordinary \(V,\Lambda\) pair. The second vertex is the ordinary gaugino–gluon coupling with an exterior gaugino. With the gaugino momentum \(k\) entering the antifield vertex, the rooted ordinary fermion edge is \(-P_F Cg\gamma_M T^b=+ig\not k\gamma_M T^b\) times its scalar propagator. The action factors give \(-i T^bT^b=+iC_A\) and the spin chain is \(\gamma^M\not k\gamma_M=(2-d)\not k\). Each internal field is distinct. By the exchange \(k\leftrightarrow p-k\), the integrated left-ordered action coefficient is \(+(i/2)g^2 C_A(2-d)\,\bar\xi P\Lambda\, I_{11}(p)\), where \(I_{11}\) is the two-edge scalar bubble. Relative to the tree \(s_\xi D\), its transformation coefficient is \(g^2 C_A(d-2) I_{11}/2\). The dimensional factor \(1-e\) for \(d=4-2e\) multiplies the pole. Thus the finite heat-minus-DR difference is \(\mathfrak c(1-K)\) times the tree transformation.

2. **Ghost and mixed auxiliary–vector.** The exterior \(D^\ddagger\) comes from the ordinary gauge term \(+gD^\ddagger T^b D^b c\) in left order. The nonlinear rigid auxiliary vertex at the other end, on its shifted interior \(D^\ddagger=-ic'\), is \(+igc' T^b V_M^b\bar\xi\gamma^M\Lambda\). This is the same ordered odd Gaussian \(\alpha c+c'\beta\) as in the [vector-antifield calculation](rigid-vector-antifield-bubble.md). The Schur term is \(-\alpha M_0^{-1}\beta\), which carries \(+ig^2 C_A\) after color contraction. The bosonic edge is now \(\langle D(\ell)V_M(-\ell)\rangle=-\ell_M\mathcal D(\ell)\), with \(D^\ddagger(-p)\) at the \(D(\ell)\) endpoint and \(k+\ell=p\). The integrated left-ordered coefficient is \(-(i/2)g^2 C_A\bar\xi P\Lambda\,I_{11}\). Relative to \(s_\xi D\) it is \(+g^2 C_A I_{11}/2\), with no dimensional trace. The finite scheme difference is \(-\mathfrak c K/2\) times the tree transformation.

These are the only primitive two-cubic assignments: one exterior \(D^\ddagger\) at either its rigid or gauge vertex, with the only admissible other exterior physical gaugino as displayed. No relevant quartic contains \(D^\ddagger\), and the canceled free chiral antighost–gaugino coupling is not an extra interaction. Together,
\[
 \delta s_\xi D=\mathfrak c\,(1-\tfrac32K)\,s_\xi D
\]
for the indicated linear vertex, before independent finite bulk choices.

In contrast, the ordinary \( \xi\Lambda^\ddagger D \) row has no primitive graph. The exterior \(\Lambda^\ddagger\) sits either at its nonlinear rigid curvature vertex (two vector endpoints) or at its gauge vertex (one ghost and one gaugino endpoint). The only shifted ordinary vertex with exterior \(D\) is \(c'Dc\), with two ghost endpoints; it can connect to neither pair. There is no quartic with the declared rigid and antifield degrees or free rigid ghost mixing. Thus the **ordinary** one-loop contribution to the \(D\) entry of \(s_\xi\Lambda\) is zero. This does not constrain finite counterterms chosen separately.

## 2. An independent cancellation in the rigid auxiliary Ward sum

Project the source-free quadratic one-loop master-equation **difference** to \(D(-p)\bar\xi P\Lambda(p)\). For this projection use uneliminated \(B'\); the tree action has \(-D^2/2\) and no \(DV\) field-only term. The classical variations of the gaugino kinetic action (through its \(D\) variation) and of \(-D^2/2\) cancel, by the off-shell free rigid identity. Equivalently the second yields \(-iD(-p)\bar\xi P\Lambda(p)\) and the first yields its negative. Normalize the loop terms relative to this \(-i\) tensor, in units \(\mathfrak c\).

* From the auxiliary kinetic graph difference, \(+\!K\): the [matched \(DD\) Hessian](linear-brst-finite-restoration.md#1-auxiliary-field-and-antifield-two-point-kernels) is \(-\mathfrak c K\), against tree \(-1\).
* From the auxiliary antifield row above, \(1-\tfrac32K\).
* From the ordinary gaugino kinetic difference, \(-\!(1-K)\): its coefficient \(a_\Lambda=1-K\) multiplies the opposite tree variation.
* From the ordinary \( \xi\Lambda^\ddagger D\) variation, \(0\).
* From the mixed field difference \(V_\mu(-p)D(p)\mathfrak c Kp^\mu/2\), \(-K/2\): writing it instead as \(D(-p)V_\mu(p)\) changes the momentum sign, and \(s_\xi V_\mu(p)=-i\bar\xi\gamma_\mu\Lambda(p)\).
* The longitudinal restoring \((\partial V)^2\) term has no \(D\) and contributes zero here. The multiplier and nonminimal terms cannot contribute to this exterior two-field projection with \(B'\) retained.

The sum \(K+(1-\tfrac32K)-(1-K)-K/2=0\) cancels exactly before imposing any field equation. This is a check on the **common-gauge, infinite-\(L\), rigid auxiliary projection** of the regulator difference. It does not imply equality of the complete one-loop actions or completion of \(s_1\): the transverse \(V\Lambda\) projection, the remaining longitudinal and nonminimal rigid projections, the explicit bulk restoring action, and composite operator sewing remain separate.
