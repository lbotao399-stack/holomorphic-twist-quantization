# Stage 29: counterterms in the quantum supercharge, one loop and all loops

**Question (2026-11-29).** In a physical (Costello heat-kernel or DR) computation of $s_n$, the counterterms of $S$ appear in the graphs. How do they enter? Graphs whose cut joins only interaction vertices should cancel against counterterm effects through the QME, but not all of them do. The goal: quantize the physical theory in Costello's BV with arbitrary finite counterterms (subject only to the QME) and prove that one recovers the $Q_n$ of the twist, at all loops.

**Answer** ([`report/counterterm_independence.tex`](report/counterterm_independence.tex)). This is a drop-in, new subsection 9.3 before the fan-integral subsection. The patched article, which also contains the stage-28 §8.3, is [`report/article_with_stage29.pdf`](report/article_with_stage29.pdf), pp. 68–71. The argument map is [`report/argument_map.pdf`](report/argument_map.pdf).

1. **Lemma 9.5: tree-level identities**, with the tree field map $\varphi_L=\varphi+P\,\partial S_{\rm cl}(\varphi_L)$ and $G_L=\partial\varphi_L/\partial\varphi$.
   - $\partial S_0[L]=(\partial S_{\rm cl})(\varphi_L)$.
   - The classical defect flows by evaluation, and $\hat s_{L,0}R_{L,0}=R_{L,0}s+Y_{D_0(\varphi_L)}$.
   - $\Delta_LR_{L,0}\mathcal O=$ (cut dressed on both sides, loop through $\mathcal O$) $+\,Y_{\Delta_LS_0[L]}(\mathcal O)$: the graphs whose cut joins interaction vertices are $\mathcal O$ attached by one propagator to the bulk defect.
   
   All are checked **exactly** (rational arithmetic, order by order to $\lambda^5$) in a zero-dimensional model with random $P$, $K_0$, $Q$: `toy_check.py` → `toy_check.json`.
2. **Prop. 9.6: exact one-loop decomposition**, for any finite counterterms and any $L$:
   $$s_1=\{S_1^{(0)},-\}-\Delta_{\widetilde K_L}+[s,\zeta_L],\qquad \widetilde K_L=(G_LK_LG_L^{\sf T})\circ\varphi_L^{-1},\quad S_1^{(0)}=S_{{\rm int},1}[L]\circ\varphi_L^{-1}.$$
   - Class (b), the cut only among interaction vertices, is eliminated exactly by the QME.
   - Every order-$\hbar$ counterterm enters only through the contact derivation $\{S_1^{(0)},-\}$.
   - The Koszul bracket on $\mathrm{BPS}_1$ is the dressed-cut bracket.
   - A finite closed $\delta S$ changes $d_1$ only through its $\bar W$ class.
3. **Lemma 9.7: first differing order.** $\hat s'-\hat s=\hbar^n(\{\delta S,-\}+[s,\zeta_n])$.
4. **Lemma 9.8: homotopies of quantizations act on local operators** by filtered isomorphisms $T=\mathrm{id}+O(\hbar^n)$.
   - Construction: lift along the dg source pair (Kan fibration), as for $\mathcal T_{\rm twist,\hbar}$.
   - Scale-$L$ generator: $-\{\Psi[L],-\}_L$, from $\partial_tS[L]=\hat s_L\Psi[L]$.
5. **Thm 9.9: counterterm independence and recovery of the holomorphic $Q_n$.**
   - Pages depend on the counterterm choice only through $\bar W(\hbar)$.
   - For every choice they equal the holomorphic pages at $\bar W(\hbar)$.
   - Adding finite antichiral counterterms $-\hbar^n\int d^2\bar\theta\,\bar W_n$ order by order gives $\bar W(\hbar)=\bar W$, i.e. the counterterm-free holomorphic $Q_n$ at the classical coupling. Every quantization with $\bar W(\hbar)\in\exp(\hbar\mathfrak f)\cdot\bar W$ has the same pages.
   - BMHV DR with arbitrary restoring counterterms is covered via the main theorem (Input 7.9).
   - With graph-generated finite counterterms, $\bar W(\hbar)\in\exp(\hbar\mathfrak f)\cdot\bar W$ at one loop always, and to all orders for multiplicity-free $\bar W$ (stage 28).

**Scope.**
- The heat-kernel argument works in gauge $Q^{\rm GF}_{\rm std}$ and uses Costello's Kan-complex statements (Input 7.1) over the dg source pair.
- DR enters through the main theorem of renormalization, used as an input as in stage 27.
- Toy signs are those of even fields; graded signs follow the Koszul rule.
