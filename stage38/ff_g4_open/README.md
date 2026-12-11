# Stage 38 / ff_g4_open: open-colour order g^4 of s_1(f̂_A f̂_B) at c = Φ‡ = 0

Engine: Stage 36 `run_ff4.py` (588 graphs: pentagons with 4/3/2/1 gaugino propagators, boxes with a quartic vertex,
curvature boxes on the nonlinear part of f, quartic-vertex triangles with a curvature leg, one-site hat-gluon triangles).
Colour kept open: 672 colour entries. Engine units as in stage36/ch3_2_3_5 (engine s_1(𝔣𝔣) = −¼ s_1(f̂f̂)).

Results (`out/ana_g4_open.log`, `out/g4_open_fit.json`, `out/g4_families.json`):

- poles: 0; non-BPS outputs (V₋, λ_a, ∂₋): 0 in the one-site and the two-site part.
- one-site part = −¼[s_1(f̂_A) f̂_B + f̂_A s_1(f̂_B)] at g^4 from eq. (6.14) (ratio 1, residual 2·10⁻¹⁴).
- two-site part = g^4 part of the ∇-completion of [g^2 two-site kernel + T4ch + Wch] (Stage 36 g^2/g^3 fits),
  residual 8.5·10⁻¹⁵. Modulo im s_0: data − cov(g^2 kernel) − cov(Wch) = 9·10⁻¹⁵; T4ch at g^4 is s_0-exact.
- Wch at g^4 (from f_{++} complete in the chain term) is not s_0-exact (norm 6.08); it is cancelled in s_1' by the rotation
  image of the pair redefinition (6.17), see `../s0_algebra/check_wch.py` (identity exact on su(3), every colour component).
- `chk_g3.py` reproduces the Stage 36 g^3 open fit with the same predictor (residual 7·10⁻¹⁵); `chk_sym.py`: A↔B symmetry.

Conclusion used in Paper I, Theorem 6.5 (6.16): at c = Φ‡ = 0, modulo im s_0, s_1'(f̃_A f̃_B) equals the ∇-completed
g^2 two-site kernel at g^2, g^3 and g^4; dimension and degree forbid any output at g^{≥5}.
