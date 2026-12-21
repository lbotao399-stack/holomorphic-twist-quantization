# Conclusion for the physical-to-holomorphic comparison

[Calculations and commands](RESEARCH.md) · [All one-loop terms](stage85/LOOP.md) · [Connected cuts](stage86/README.md) · [Gaugino coefficient](stage91/README.md)

**Scope.** Work perturbatively on flat four-space with off-shell $\mathcal N=1$ vector and chiral multiplets, compact reductive gauge group, fixed unitary matter action and vanishing perturbative gauge anomaly. Use a restored BV action and matched couplings and composite prescriptions. Higher derivative interactions are formal insertions. The result is an equivalence of local complexes in this scope. A finite change of operator basis changes the individual coefficients.

## What reduces the graphs

In the [split gauge](stage81/README.md) let $P_S,P_H$ be the full and retained heat propagators over $[\varepsilon,L]$. The acyclic tail $A_\ell$ pairs the free contracting homotopy against the heat BV kernel. On weights, $\partial_P$ contracts two slots along $P$, $\pi$ projects the external legs and $p_\ell=\pi\exp(\hbar\partial_{A_\ell})$. Then
$$
 P_S=P_H+A_\varepsilon-A_L,\qquad
 p_L e^{\hbar\partial_{P_S}}=e^{\hbar\partial_{P_H}}p_\varepsilon .
$$
The contraction of the open ends cancels the long-time tail. Each connected component of short lines becomes a retained vertex. For split bare interaction $I_S^B$ and insertion $\mathcal O^B$, **including both sets of counterterms**, the insertion at the retained input is
$$
 \mathcal O_H^B=
 \frac{p_\varepsilon(\mathcal O^B e^{I_S^B/\hbar})}
      {p_\varepsilon(e^{I_S^B/\hbar})}.
$$
This is a finite-cutoff identity. Obtain the local coefficient by [subtracting the retained graphs](stage82/PUSH.md) and [transporting the gauge](stage82/CUT.md). Replacing the short tail by a delta inside a divergent cycle loses finite terms.

For a point polynomial with $m$ ordered factors, use [the one-loop formula](stage85/LOOP.md) on the $m$ singles and $m(m-1)/2$ connected pairs, retaining the connection inside every covariant derivative. The [connected expansion](stage86/README.md) bounds the number of active slots of the variation at loop order $n$ by $n+1$ in the specified prescription. Arbitrary extra finite operator mixing must be applied separately. The [ordered cut](stage90/README.md) gives the holomorphic triangle by summing the three choices of shortest heat time. The [gaugino cut](stage91/README.md) measures the Ward variation of the plus connection, including its prescribed one-loop bulk vertex.

## Physical charge and inverse

For the restored untwisted variation $s_n$ at loop order $n$, let $D_1^{(n)}$ denote its part linear in the commuting ghost of $Q_-$. With the loop coefficients of the gauge-class projection $\pi_{\rm BRST}$ and inclusion $\iota_{\rm BRST}$,
$$
 Q_n=\sum_{\substack{i+j+l=n\\\mathrm{loop\ partitions}}}
 \pi_{\rm BRST}^{(i)}D_1^{(j)}\iota_{\rm BRST}^{(l)} .
$$
The [degree count](RESEARCH.md#2-order-of-operations) distinguishes rigid ghost powers from loop and coupling orders. For the [forward and reverse maps](stage85/README.md) $F,G$, physical charge $Q_\hbar$ and relative differential $s_\hbar^{\rm rel}$, the explicit homotopies $K_{\rm phys},K_H$ give
$$
 \begin{aligned}
 FQ_\hbar&=s_\hbar^{\rm rel}F,&
 Gs_\hbar^{\rm rel}&=Q_\hbar G,\\
 1-GF&=Q_\hbar K_{\rm phys}+K_{\rm phys}Q_\hbar,&
 1-FG&=s_\hbar^{\rm rel} K_H+K_Hs_\hbar^{\rm rel}.
 \end{aligned}
$$

## Regulator and other theories

For the [fibrewise BMHV lift](stage87/README.md) of the physical Hamiltonian $S$ and source $\mathcal O$,
$$
 \{S^\sharp,\mathcal O^\sharp\}_d=\{S,\mathcal O\}^\sharp,\qquad
 S_{\rm tot}=S^\sharp+\mathcal E .
$$
Keep the full continued inverse. The sourced BV defect contains $\{\mathcal E,\mathcal O^\sharp\}_d$ and the changes of source counterterms. Strict equality for the full continued Hamiltonian fails in general on antifields.

The extensions have separate hypotheses. See [four-dimensional effective vertices](stage43/EXTENSIONS.md), [ABJM at zero flux](stage47/README.md), [magnetic sectors](stage77/README.md), [three-dimensional Chern–Simons supergravity](stage49/README.md) and [pure old minimal four-dimensional supergravity near a flat coframe](stage50/README.md). These calculations leave general magnetic sectors and arbitrary supergravity theories open.

[Score](SCORE.md) is a repository self-assessment. [Historical numerical checks](stage60/README.md) establish reproducibility within their recorded tolerances. They give no external verification of the arguments.
