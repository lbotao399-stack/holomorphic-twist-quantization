# Stage 27: renormalized BV canonical transformations and the universal one-loop bracket

**Question (2026-11-29).** Stage 26 found the same one-loop supercharge kernel in two quantizations that share no regulator,
no gauge and no breaking mechanism:
- dimensional regularization (BMHV, two different $\gamma_5$ continuations) in Lorenz–Feynman gauge;
- the heat kernel in split gauge, followed by the twist transfer.

What does that mean for Costello's BV formalism, organized with pAQFT?

**Answer** ([`report/ren_canonical.tex`](report/ren_canonical.tex), drop-in at the end of the article's pAQFT section; argument map [`report/argument_map.pdf`](report/argument_map.pdf)):

1. **Renormalized BV canonical transformations** (Definition `ren-canonical`, Proposition `ren-canonical`). These are filtered maps $T = T_0+\hbar T_1+\cdots$ that intertwine the renormalized quantum BV differentials on local operators, where $T_0$ is an algebra automorphism. There are three sources:
   - changes of prescription with finite counterterms, $\widetilde{\mathcal S} = \mathcal S\circ Z$ with $Z(S)\neq S$ allowed. This gives $\widetilde s_1 = s_1 + \{z_1,-\} + [s,\zeta]$ with $sz_1 = 0$, generalizing the article's Prop. `amwi_op`(2);
   - classical canonical transformations;
   - Costello homotopies: the gauge path and the twist transfer of Thm. `obs`.
2. **Universality of the one-loop bracket** (Theorem `ren-bracket`). On $\mathrm{BPS}_1 = H(\mathcal F, s)$, any such map changes $d_1$ only by conjugation with $T_0$ and by a derivation $\{z_1,-\}$. So the Koszul bracket $\langle X,Y\rangle_1 = d_1(XY) - d_1(X)Y \mp X d_1(Y)$ is the same for every regularization, scheme, finite counterterm, coupling redefinition and gauge.
3. **The bracket is the two-site (fan) kernel** (Lemma `ren-two-site`). At orders $g^2$ and $g\bar W$, $d_1$ is second order on letter words.
4. **Check.** In dimensional regularization the spectator (derivation) graph terms cancel exactly in all 26 letter families. So with minimal subtraction $d_1 = \langle\,,\rangle_1 + \{\delta S_{\rm fin},-\}$ on letter pairs: the BMHV symmetry-restoring counterterms enter only through a derivation. Run with `python3 stage27/onesite_check.py` → `onesite_gen.json`; it needs the stage26/chiral engine outputs.

**Physical consequences** (in the drop-in):
- (i) Scheme dependence of the one-loop supercharge is a renormalization of letters and couplings; this is exactly the freedom $\bar W(\hbar)$, $\exp(\hbar\mathfrak f^F)$ of Thm. `comparison`.
- (ii) At matched couplings, one-loop lifting ($\mathrm{BPS}_2$) is given by the fan kernel in any scheme, DR/MS-bar included.
- (iii) The Konishi anomaly is the bracket $\langle\bar\phi_I,\hat\psi_+^I\rangle_1\propto T(\mathcal R)\,\bar\lambda\bar\lambda$. It is scheme independent, but its mechanism moves with the regularization: the heat-kernel triangle, $\Delta_{\rm SUSY}$, or $\Delta_{\rm BRST}$.
- (iv) The glueball relation is $\langle\hat{\mathfrak f},\hat{\mathfrak f}\rangle_1$.

**Scope.** The theorem concerns $s$-closed words. The open-index, network-by-network agreement of Stage 26 is stronger than the theorem requires. The main theorem of renormalization is used as an input for the BMHV prescription; it is proved in [DFKR] for scalar fields.
