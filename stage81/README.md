# Exact heat-kernel reduction with action and insertion counterterms

[Physical starting point](DRESS.md) · [The inverse and homotopy](HOMOTOPY.md) · [A finite auxiliary vertex](#4-a-finite-vertex-with-arbitrarily-many-contact-ends) · [Matrices](lines.py) · [Contraction check](fibre.py)

## 1. The same edge at the two ends of a heat interval

Use the [Stage 23 component variables](../stage23/manuscript_free.py) and [Stage 45 signs on functions](../stage45/GAUGE.md#1-which-marked-lines-compute-transport). The weight is $\exp(I/\hbar)$, with the conversion from the physical action in [DRESS](DRESS.md). The free differential $M$ includes the linear supersymmetry at $\xi^-=1,\xi^+=0$. On linear functions, $\pi,\iota$ project to and include the Dolbeault complex, $\Pi=\iota\pi$, and $h$ satisfies
$$
 Mh+hM=1-\Pi,\qquad h^2=h\iota=\pi h=0 .
$$
Extend $\pi,\iota$ by substitution. At momentum $q$ the heat pairing is $K_\ell=e^{-\ell q^2}K$. Pair two linear functions $x(q),y(-q)$. The split gauge operator $\Pi G_0\Pi+q^2 h$ gives the **exact** propagator
$$
\begin{aligned}
 P_H(\varepsilon,L)(x,y)
 &=-K(\Pi G_0\Pi x,y)\int_\varepsilon^L e^{-\ell q^2}d\ell,\\
 A_\ell(x,y)&=-K(hx,y)e^{-\ell q^2},\\
 P_S(\varepsilon,L)&=P_H(\varepsilon,L)+A_\varepsilon-A_L .
\end{aligned}
$$
Here $G_0$ is the standard gauge operator, $H$ labels the retained lines, $S$ the split theory. The $A_\ell$ in this formula is the acyclic heat tail, distinct from a block of the gauge operator. It has no massless pole. The formula holds also at $q=0$. Use $\partial_P$ for Wick pairing, including the factor $1/2$ on a symmetric second derivative. Write $\Delta_{K_\ell}$ for the odd BV pairing. With $K_{H,\ell}(x,y)=K_\ell(\Pi x,y)$,
$$
 [M,\partial_{A_\ell}]=\Delta_{K_\ell}-\Delta_{K_{H,\ell}} .
$$
On a pair the left side is $-A_\ell(Mx,y)-(-1)^{|x|}A_\ell(x,My)$. Moving $M$ through $K$ gives $K_\ell((hM+Mh)x,y)$. All kernels have constant field coefficients. The next commutator vanishes.

On exponentials apply $p_L=\pi e^{\hbar\partial_{A_L}}$. The retained differential is $\bar\partial=\pi M\iota$ on generators. Then
$$
\boxed{\begin{aligned}
 (\bar\partial+\hbar\Delta_{K_{H,L}})p_L
   &=p_L(M+\hbar\Delta_{K_L}),\\
 p_L e^{\hbar\partial_{P_S(\varepsilon,L)}}
   &=e^{\hbar\partial_{P_H(\varepsilon,L)}}p_\varepsilon .
\end{aligned}}
$$
The second identity follows by addition of commuting contractions and $\Pi h=h\Pi=0$. On the right use the retained pairing on retained slots. The term $-A_L$ in the internal line cancels the contraction of *open* acyclic endpoints at $L$. Setting those endpoints to zero at the start loses this term. A cut of the eliminated line is exactly the complementary part of the BV pairing in the first identity.

## 2. Which graphs are collapsed?

Let $I_S^B=I_S+C_\varepsilon^S(I_S)$ be the bare interaction with the signed local counterterms of the chosen prescription. Use independent smooth compact tests and right source parameters as in [SOURCES §1](../stage43/SOURCES.md). For an operator $\mathcal O$, write $\mathcal O^B=\mathcal O+d C_\varepsilon^S|_{I_S}\mathcal O$ for its coefficient in the bare interaction. More generally use the given bare source series, with its own finite coefficients. Before removing $\varepsilon$ the retained input is
$$
 \exp(I_H^B/\hbar)=\pi e^{\hbar\partial_{A_\varepsilon}}\exp(I_S^B/\hbar),
 \qquad
 \mathcal O_H^B=
 \frac{\pi e^{\hbar\partial_{A_\varepsilon}}(\mathcal O^B e^{I_S^B/\hbar})}
      {\pi e^{\hbar\partial_{A_\varepsilon}}e^{I_S^B/\hbar}} .
$$
This $I_H^B$ can be nonlocal over distances of order $\sqrt\varepsilon$. For two labelled sources, the second derivative of $I_H^B$ is the transferred two-source vertex plus $\hbar^{-1}$ times the connected pairing of the first derivatives. The connected pairing subtracts their product. Higher coefficients follow by taking the same logarithm before extracting the labels.

To see the weights, label all half-edges first. In the second identity of §1 every contracted pair is either $P_H$ or $A_\varepsilon$. Remove the $P_H$ edges. Each connected component, including an isolated vertex, is one term of $I_H^B$ with open legs. Rejoining gives the unique original coloured pairing. For $e$ edges with $j$ of the second type the exponential weights agree by $\binom ej/e!=1/(j!(e-j)!)$. The input factorials are unchanged. Taking the quotient by the permutations of identical vertices and slots gives $1/|\operatorname{Aut}|$ with all marks fixed. Every colour has the same Koszul permutation of the labelled slots in the two orders. Loop degrees add since $e-v+1$ adds under contraction of connected components. Explicit powers of $\hbar$ on vertices add separately.

This proof treats a forest counterterm on its actual open slots. It never assigns a new vertex the valence or the complementary-slot count of one of its constituent vertices. It also applies to a specified finite operator mixing. If a counterterm violates the master equation, its defect is transported by §3. A differential on observables requires a restored solution.

## 3. Local output, including overlapping subtractions

Use Costello's local heat subtraction on finite-jet vertices, at each fixed source, interaction and loop order. Keep all Taylor terms on external tests required by the [subgraph degree](../stage43/SOURCES.md#1-source-jets-and-ultraviolet-locality). Assume the free heat contraction above and these local extensions, with finite choices fixed on both sides. The following construction uses no convergence in the interactions. The effective action at $L$ is $W_L=\hbar\log\lim_{\varepsilon\downarrow0}e^{\hbar\partial_P}e^{I^B/\hbar}$.

There is a unique local sourced series $\mathcal T$ in the retained prescription determined by
$$
 \boxed{\displaystyle e^{W^H_L(\mathcal T(I))/\hbar}
       =p_L e^{W^S_L(I)/\hbar}.}                                      \tag{1}
$$
Here $I$ denotes the entire split input. The retained tree term linear in $I$ is $\pi I$. The nonlinear tree terms include all acyclic trees. To compute a coefficient, proceed as follows.

1. Polarize **all** original vertices. Use (1) on either side at smaller total label count. In the retained expansion at the new count insert every partition into two or more blocks using those outputs. This includes retained counterterms on the blocks and their collisions. Subtract this expression from the right side. Equivalently use connected logarithms.
2. At that count subtract the retained dressings of the one-block outputs of strictly lower loop order. The coefficient left at the specified loop order is the new local vertex, since the undetermined one-block tree dressing at zero background is the identity. Include vacuum terms.
3. To read a point operator from one test, integrate every derivative of that test onto its coefficient. For several tests keep the resulting local distribution. Only after this step may constant bulk tests be used in a local coefficient.

Proof of locality. The right side exists because $A_L$ is smooth for $L>0$ and acts on the already renormalized coefficients at that scale. In a region split into disjoint groups of vertex supports the renormalized exponentials factor into the group exponentials and all cross contractions. This follows by the forest formula since every subgraph joining different groups has zero local subtraction there. On that region $P_S(0,L)-P_H(0,L)=-A_L$, because $A_\varepsilon$ and every fixed derivative tend to zero off the diagonal faster than every cutoff power. Cross contractions from $p_L$ cancel exactly this difference. Within each group (1) holds by induction. Every noncoincident configuration admits such a separation. Thus the first remainder is supported on the total diagonal. At one block the lower-loop dressings are self-pairings of a single local vertex, hence have the same support in the tests. Finite scaling degree gives a finite number of normal derivatives of delta. The external fields also sit at the original vertices, so these coefficients depend on their finite jets there. The argument applies to products of tests and to their derivatives. It does not require the coincident limit of a product computed only at separated points.

Between two positive scales the second identity of §1 gives exactly the retained heat evolution. Both sides of (1) therefore have the same flow. Uniqueness in the two filtrations proves independence of $L$. In particular, replacing $A_\varepsilon$ by $A_0$ inside a remaining divergent retained loop before step 1 is unjustified.

Write $D^S,D^H$ for the two local master fields, defined by applying the scale BV operator to the exponential and pulling back its derivative as in [Stage 45 §2](../stage45/GAUGE.md#2-graph-formula-on-every-column-before-any-projection). Apply the first identity of §1 to (1). Injectivity of the retained tangent in the two filtrations gives
$$
 d\mathcal T_I D^S(I)=D^H(\mathcal T(I)).
$$
At $D^S(I)=0$, the one-source map $p=d\mathcal T_I$ obeys $p\,s^S_\hbar=s^H_\hbar p$ for the derivatives of those fields. Its finite-scale counterpart is precisely the ratio in §2 with $A_L,W^S_L,dW^S_L\mathcal O$ in place of the short tail and the two bare inputs. [HOMOTOPY](HOMOTOPY.md) gives the section, the lost exact component and the full nonlinear homotopy.

## 4. A finite vertex with arbitrarily many contact ends

Take the coefficient of gauge coupling zero and chiral potential zero with arbitrary invariant polynomial $\bar W$ in any matter representation. From the [actual matrices](lines.py), in the Stage 23 variables,
$$
 \pi F^I=0,\qquad
 A_\ell(F^I,\bar F_J)=-\tfrac13\delta^I_J e^{-\ell q^2},\qquad
 A_\ell(F^I,\psi^{\ddagger+}{}_J)=\tfrac{i\sqrt2}{3}\delta^I_J e^{-\ell q^2}.
$$
The retained line vanishes between any two of $F,\bar F,\bar\psi,\bar\phi$. Of these slots only $F,\bar F$ pair on the tail. Add any local terms in $F,\bar\phi$ and their jets, including finite counterterms in the bulk and any number of sources. In a surviving component every $F$ must attach to one distinct $\bar F_I\partial^I\bar W$ leaf. The barred spinor interaction has no such leaf. The $r!$ assignments of $r$ leaves cancel the expansion factorial. There is no cycle. Therefore in the absence of additional finite subtractions on this sector the exact substitution on these terms is
$$
 \partial_{\mu_1}\cdots\partial_{\mu_j}F^I
 \ \longmapsto\
 -\tfrac13\partial_{\mu_1}\cdots\partial_{\mu_j}\partial^I\bar W(\gamma),
 \qquad \bar\phi_I\longmapsto\gamma_I .
$$
In particular a symmetric invariant finite coefficient $C_{IJ}$ multiplying $\hbar F^IF^J/2$ contributes
$$
 \frac{\hbar}{18} C_{IJ}\partial^I\bar W(\gamma)\partial^J\bar W(\gamma).
$$
The identical calculation works with a right insertion test. This tests a general source, without imposing the Ward identity on the single added monomial. For the matched action and the projected letters of [Stage 42](../stage42/split/README.md), the additional slot cancellations there recover its simpler answer. For general action and source choices (1) determines which retained couplings and operator changes to match.
