# The deformation cohomology with matter: hypothesis (S) settled

Hypothesis (S) of Stage 8 said that $H^0$ of the admissible deformation complex of the holomorphic theory is spanned by marginal deformations of $\bar W$. It holds, in a sharper form. Full statement and proof: Section 5 of the article (`article/main.pdf`).

## Result

For semisimple $\mathfrak g$ and $R$-charges in $(0,2)$,

$$
H^{-1}\cong\{m\in\mathfrak f:\ m\cdot\bar W=0\},\qquad H^0\cong\mathrm{Marg}\,/\,\mathfrak f\cdot\bar W ,
$$

where $\mathfrak f$ is the complexified flavour algebra commuting with the $R$-charge and $\mathrm{Marg}$ the invariant cubic polynomials of $R$-charge two. There are no other classes.

## How

1. **Enumeration.** Subtracting the $U(1)'$ charge condition from the weight condition leaves one equation with positive terms. In degree $-1$ the only types are $BA$, $\beta\gamma$; in degree $0$ they are $B\bar\partial A$, $BAA$, $(\partial^*A)^2$, $\beta\bar\partial\gamma$, $\beta A\gamma$, $\gamma\gamma\gamma$. Also enumerated by machine for three values of the charge.
2. **Filtration** by the number of $B$ legs, then of $\beta$ legs. Three pieces: pure gauge ($H^{-1}=H^0=0$), matter bilinears ($H^0=0$, $H^{-1}=\mathfrak f$; uses that an intertwiner vanishing on commutators vanishes for semisimple $\mathfrak g$), functions of $\gamma$ (closed cubics are the invariant polynomials). The connecting map is $m\mapsto m\cdot\bar W$.
3. **Machine computation** (`check_S.py`, engine `hol.py`): the holomorphic theory is written directly in components with matrix-valued fields, its interaction is solved from the master equation, and the differential is evaluated on all invariant structures.

| theory | $\dim C^{-1}$ | $\dim C^0$ | $H^{-1}$ | $H^0$ |
|---|---|---|---|---|
| pure gauge | 3 | 9 | 0 | 0 |
| adjoint, one flavour, $\bar W=0$ | 6 | 25 | 1 | 1 |
| adjoint, one flavour, $\bar W=\operatorname{tr}\gamma^3$ | 6 | 25 | 0 | 0 |
| left module, one flavour | 6 | 25 | 1 | 0 |
| adjoint, two flavours, $\bar W=0$ | 15 | 81 | 4 | 4 |
| adjoint, two flavours, $\bar W=\operatorname{tr}\gamma_1^3+\operatorname{tr}\gamma_2^3$ | 15 | 81 | 0 | 0 |
| adjoint, two flavours, $\bar W=\operatorname{tr}\gamma_1\gamma_1\gamma_2$ | 15 | 81 | 1 | 1 |
| left module, two flavours | 15 | 81 | 4 | 0 |
| adjoint, three flavours, $\bar W=0$ | 30 | 189 | 9 | 11 |
| adjoint, three flavours, $\bar W=\epsilon\gamma\gamma\gamma$ (twist of $\mathcal N=4$) | 30 | 189 | 8 | 10 |
| adjoint, three flavours, $\bar W=\epsilon\gamma\gamma\gamma+\operatorname{tr}\gamma_1^3$ | 30 | 189 | 5 | 7 |

Every row equals the prediction, which is computed separately by tensor algebra, and in every row the kernel on $C^0$ is exactly the image of $C^{-1}$ plus the closed cubic functions of $\gamma$.

The first row reproduces the Stage 5 result by an independent route (Stage 5 worked through the physical fields).

## Consequences

- "Quantize then twist" equals "twist then quantize" exactly when $(\mathrm{Marg}/\mathfrak f\cdot\bar W)^F=0$ for the imposed flavour group $F$: pure super Yang–Mills; $\mathcal N=4$ with $SU(3)$; any $\bar W$ with open flavour orbit.
- Otherwise they agree up to a formal redefinition of $\bar W$ along $\mathrm{Marg}/\mathfrak f\cdot\bar W$.
- The equivariant existence statement of Stage 8 no longer needs (S) as a hypothesis.

## Proof boundary

Proved: the enumeration; the filtration argument. Computed: the table, for matrix-valued fields and single-trace functionals. The pure-gauge piece for a general semisimple algebra is now proved directly (Stage 13, Lemma on the rigidity of the bracket: it is $H^2(\mathfrak g,\mathfrak g)^{\mathfrak g}$ modulo rescalings, zero by Whitehead's lemma), and checked from structure constants for $\mathfrak{sl}_2$, $\mathfrak{sl}_2\oplus\mathfrak{sl}_2$, $\mathfrak{sl}_3$, $\mathfrak{so}_5$. Abelian factors add charge deformations and are excluded.
