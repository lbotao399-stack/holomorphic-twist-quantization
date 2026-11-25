# Focused source audit

## Verified primary source

Minghao Wang, *Feynman Graph Integrals on C^d*, arXiv:2401.08113v4 (3 December 2025), official [HTML](https://arxiv.org/html/2401.08113v4) and [PDF](https://arxiv.org/pdf/2401.08113): Definition 3, Remark 2, Section 2.3, Theorem 5, Corollary 4, Theorem 6.

Theorem 5/Corollary 4 really allow arbitrary finite holomorphic derivative decorations and arbitrary vertex valence. Their test form is smooth and compactly supported on the product of *all* vertex positions. Self-loop graphs vanish at positive cutoff (Section 2.3). Theorem 6 separately gives local holomorphic boundary operations; finiteness does not imply their vanishing.

Checked the user's `All-loop-holomorphic-kernels/main.tex`, GitHub blob `ffa0f071313c32d7dd05d53165c4a2b81ee61b29`. Its physical letters are zero-form `c,b,gamma,beta` and holomorphic derivatives; relative operators exclude the undifferentiated ghost and impose gauge invariance. Its cited Wang theorem is the correct theorem for the direct holomorphic insertion graphs. The direct physical comparison remains explicitly assumed in that article.

## What can be strengthened now

`source-realization-note.tex` proves the application to finitely many smeared polynomial finite-jet BPS insertions, with compact switching at bulk vertices. In each Wick contraction, derivatives on contracted fields become edge decorations; derivatives on remaining fields act on smooth test factors. The zero-form insertion component is selected by its test density. There is no valence restriction, so multiple B/beta source legs cause no gap in this *holomorphic analytic* statement.

This closes the avoidable blanket uncertainty about holomorphic derivative-source UV finiteness. It does not prove the split graph count for physical source vertices. It also does not justify a coincident-point pullback of a distribution or removal of all infrared switching functions.

## Actual finite source realization

Given local coefficient maps T_n and a local section pi_infinity^*, the exact recursion is

```
Z_0 = id
Z_n = -pi_infinity^* sum_{k=1}^n T_k Z_{n-k}
dZ_I = id + sum_{n>=1} hbar^n Z_n
T_hbar dZ_I = iota_infinity^*
```

On a preserved finite operator sector, add precisely

```
sum_{n>=1,a} hbar^n integral J_a(x) (Z_n O_a)(x) d^4x.
```

Equivalently precompose the full source action with `J_b(x) -> sum_a J_a(x)(dZ_I)^b_a`. Existing higher contact terms are automatically precomposed too. A differential coefficient acts by its formal adjoint on the source after integration by parts. The new operator differential is `(dZ_I)^(-1) s_hat_phys dZ_I`. Source differential and DG partner terms must be transported too; the TeX contains the full cancellation/chain formulas.

This is a *source* scheme, and requires no theorem extending it to the ordinary bulk SP group. It also proves there is no extra finite-dimensional matrix integrability obstruction. Symmetry and dimension bounds follow if T_n and pi_infinity^* preserve them.

## Cutoff locality proof added

Lemma `lem:shrinking-source-jets` now proves finite-jet locality of the cutoff pushforward. For a connected graph with E edges, V vertices, internal derivative order d and a cutoff factor epsilon^(-p)(log epsilon)^q, rescaling all relative vertex positions by sqrt(epsilon) gives the exact overall power epsilon^[-2(E-V+1)-d/2-p]. Taylor's integral remainder through order N is bounded by

```
C_Phi epsilon^[(N+1)/2 - 2(E-V+1) - d/2 - p]
      (1+|log epsilon|)^q.
```

Choose `N+1 > 4(E-V+1)+d+2p`. Only finitely many diagonal jets survive. The bound is uniform on fixed compact test supports and works before taking cancellations between divergent graphs. A finite limit, or a specified finite part, is local. Integration by parts removes derivatives of a single source and yields an actual local operator density. The assumption is a power/log cutoff expansion with a finite negative-power part, at each fixed perturbative coefficient.

The note also writes the exact finite-order heat Taylor formula for Xi_epsilon and an explicit epsilon^(N+2)/(N+2)! remainder estimate. Thus dressing's finite cross-terms with local singular counterterms are local finite-jet terms.

For gauge transport the input remains the **local family-renormalization theorem over the source algebra**, already invoked in `thm:path`. Given that input, the note explicitly proves that the path-lifting correction `integral_0^t O'_u du` preserves finite jets. Fixed Laplacian and polynomial finite-order gauge operators give a uniform derivative bound on the finite graph set. The source differential is included, and the construction is linear in square-zero sources. Consequently full transfer locality follows under this previously stated renormalization input; no additional SP realization obstruction remains. A finite-cutoff homotopy identity alone would not establish that analytic input.

## Remaining scope

Fixed engineering dimension does not by itself show the chosen sector is preserved; enlarge it if necessary. Multi-source precomposition transports an existing product extension but does not build one from source-linear data. Proper support alone or a generic abstract quasi-isomorphism still cannot substitute for the explicit cutoff/family-locality proof.

Suggested theorem wording: after the local source transfer of the earlier theorem has been established, an adapted finite-source prescription exists by Proposition `prop:finite-source-realization`; remove the additional demand `dZ_I in T_I SP_bulk`. Keep any unresolved local-transfer hypothesis explicitly located at that earlier theorem.
