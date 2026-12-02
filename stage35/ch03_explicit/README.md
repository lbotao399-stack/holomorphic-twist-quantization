# Stage 35 / ch03 explicit: diagram-level BMHV values behind Chapter 3

Per-diagram one-loop BMHV computations (pure N=1 SYM, Feynman gauge) on top of the validated Stage 25 ring engine
(`stage25/bmhv.py`, `model.py`), used for the new subsections of `article_rewrite/ch03_dr.tex`
(`subsec:bmhv-ct-diagrams`, `subsec:bmhv-deriv-diagrams`, `subsec:bmhv-extV`, `subsec:bmhv-covariant-census`).
Engine conventions are Stage 25's (weight e^{S}, nabla = d + g[V,.], gl/su(N) colour F = i C); every value quoted in
the article is a convention-free ratio (a graph over the class it contributes to, or a pole over the tree), or a
total fixed by the article's own kernel.

| script | what | result |
|---|---|---|
| `pdiag.py` | per-diagram labels, derivative letters, su(N) colour tensors, three-leg BPS reading, tree evaluator | library |
| `mext.py` | quartic gluon vertex (bar/hat parts) | library |
| `t2_ff_deriv.py` + `a2_deriv.py` | f f -> (lambdabar, V) per triangle, derivative orders 0, 1, 2 on either letter | densities gg: r1 (S1), 1-r1-r2 (S2); 3g: 1-r1 (S1), r1+r2 (S2) confirmed at every order incl. mixed patterns; each triangle gauge invariant on shell (`out/a2_deriv.log`) |
| `t6_cf_deriv.py` + `a6_cfderiv.py` | c^A f_B with d_{+b} on c: O(xi) triangles (L,c), O(xi^2) S_{lambda c'} boxes (L,L) | first-order weights (2/3, 1/3) relative to zeroth order for both triangles and boxes, i.e. (1/12, 1/24) per graph, sum (1/3, 1/6) |
| `t3_g3.py f1` + `a3_g3.py f1` | single letter f_B at g^3, channel (lambdabar, V) | gaugino triangle 1 (both orientations), three-gluon triangle 3/4 + 3/4; total 5/4 of the covariant completion = 2 + 1/2 (article units) |
| `t3_g3.py cf` + `a3_g3.py cf` | c^A f_B at g^3 xi, channel (lambdabar, V, c) | gaugino-line box +1 C_AEG C_BFH C_D^GH, gluon-line box -1 C_AEG C_BDH C_F^GH, ghost-line box +1/6 (bar) - 1/6 (hat); sum = covariant completion of (d lambdabar) c exactly (ratio 1, residual 3e-16) |
| `t5_ct.py` + `a5_ct.py` | poles of kappa f f graphs, (V,V) at g^2, (V,V,V) at g^3 | (V,V): letter bubbles 3/2 + 3/2, two-site graphs 1, total 4 eps-hat x tree (exact); (V,V,V): total 6 eps-hat x tree(kappa f_lin g d_g f) |
| `t7_signtest.py` | sign of operator insertions: gaugino kinetic density at zero momentum | insertion pole = - self-energy pole (as d/dzeta requires) |
| `t4_ff_g3.py` | glueball g^3 per diagram (L,V,V), with quartic vertex | computed (`out/g3_ff.json`), not analysed |

Not done: the glueball g^3 assembly against (nabla f) lambdabar + s_0 B_glue; the g^4 pentagons; the matter g^3 atlas;
single-Majorana complex-R graphs (no engine for that scheme here). The (V,V,V) glueball pole (6) differs from the
singular identity's non-closed piece (-2 + 2*(-4) = -10 for O^CT) by closed operators that do not vanish on
three-gluon BPS states; this was not resolved.

Memory: largest run 700 MB (t2, EMAX 4); others below 130 MB. One process at a time.
