# Stage 38 / s0_algebra: the redefinitions of Paper I, Section 6, checked exactly on su(3)

`jet.py`: classical s_0 on holomorphic jets of (c, V_{+ȧ}, λ̄_ȧ, λ‡⁻), Paper I conventions (κ = δ, su(3) f_abc);
checks s_0² = 0 and s_0 f̃_A = g C^C_{AB} c^B f̃_C. Units 1/(16π²) = 1, g = 1 (orders separate by field number).

- `check_s1prime.py`: s_1'(f̃_A) = 0 with δ_1 f̃_B = (i g² C_2/8π²) λ‡⁻_B and the pair term of (6.17); exact (norm 0).
  The covariant shift alone leaves the g³ residual (norm 4.5).
- `check_cf.py`: s_1'(c^A f̃_B) = −(g²/4π²) C^A_{FC} C^F_{BE} λ̄_ȧ^C λ̄^{ȧE} exactly, every order in g, with δ_1 on words
  (one-site plus pair terms). `check_cf_old.py`: without the pair rule on c c f̃ a g³ remainder survives.
- `check_wch.py`: the rotation image g C^C_{AD} [δ_1(c^D f̃_B) − c^D δ_1 f̃_B] f̃_C + (A↔B) at c = Φ‡ = 0 equals the chain term
  −(g³/16π²)([f|V|λ̄] − [λ̄|V|f]) V λ̄ f_{++} with f_{++} complete (g³ and g⁴ parts), difference 0.
