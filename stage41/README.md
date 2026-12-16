# Stage 41: the covariant fan at every n, and the exact no-go

Paper I, axiomatic edition (`papers/I_dr_axiomatic`), new blocks in blue:

| block | file | what it states |
|---|---|---|
| Lemma 12.16 `fan:letters` | `sections/s12b_fan.tex` | covariant letters (symmetrized `nabla_+` jets of `c, lambdabar, phibar, psitilde, ftilde`) are closed under `s_0`; `F = F_nabla (x) C[Y_i, s_0 Y_i]`; `ker ev` is the acyclic ideal of the pairs; `ev` is a quasi-isomorphism with inverse on `F_nabla` |
| Theorem 12.17 `fan:covariant` | `sections/s12b_fan.tex` | the opened `(n+1)`-slot coefficient equals the fan with `E(x) -> exp(x.nabla_+) E` (straight plus-direction lines), up to `F_nabla^(>=3) + ker ev`; every page `d_r` has the representative `(ev|F_nabla)^{-1} ev(...)` |
| Lemma 11.2 `s12a:lem:kernel` | `sections/s12a_nogo.tex` | measure kernel = bracket kernel; `Delta^2 (Phi''^dd Phi^dd Phi) = (-1)^{|Phi|+1} {Phi''^dd, {Phi^dd, Phi}}` |
| Theorem 11.4 `s12a:thm:defects` | `sections/s12a_nogo.tex` | `hbar s_1 O` = lift defect - master defect - measure defect + counterterm trees, in every regularization of Definition 11.1 |
| Corollary 11.11 `s12a:cor:sits` | `sections/s12a_nogo.tex` | the Konishi value sits in the lift or master defect; the measure term has theta-degree 0; covariant Jacobian / covariant-kernel regulators fall outside Definition 11.1 |

## Checks

- `covariant/letters.py`: exact noncommutative check of the closure formula (12.26) for `k <= 6`, adjoint and matter letters, both parities, and of `D^k c + 2 D^{k-1} lambdabar in ideal(V, s_0 V)`. Output `covariant/letters.json`.
- `kernel/bv_kernel.py`, `kernel/bv_kernel_odd.py`, `kernel/bv_kernel_cross.py`: finite-dimensional BV algebras with a field-dependent matter kernel. They check the first line of (11.2), the sign `(-1)^{|Phi|+1}` of the second line for even and odd gauge-multiplet fields and for cross-species kernels, and `Delta^2 = 0` for constant kernels (monomials of degree <= 4). Outputs `kernel/*.json`.

Run: `python3 stage41/covariant/letters.py` (8 s, 21 MB), `python3 stage41/kernel/bv_kernel*.py` (< 1 s each).

## Not evaluated

- No graph computation at `n >= 2` with external gluons; the all-`g` statement is structural (Lemma 12.16 + Theorem 12.13).
- The `k >= 3`-letter words of `[s_n]_{n+1}` are not determined; the remainder in `ker ev` is fixed only up to the acyclic ideal (it is `s_0`-exact on page representatives).
- The superspace kernel statements are proved inside Definition 11.1 (second-order Laplacian, fields paired with antifields).
