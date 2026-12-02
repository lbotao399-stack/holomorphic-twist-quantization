## Conventions and the C135 conversion

**Engines.** All numbers are produced with the stage31/oneloop engine conventions (C111 colour signs, gl(2)
double-line adjoint benchmark with `W = y tr(phi^3)/3`, `Wbar = ybar tr(phibar^3)/3`, weight exp(-S/hbar) through the
article d_P = -(engine propagator), s_1 and O^(1) = -chain, units 1/(16 pi^2)). Odd operators carry the source eta;
every result quoted as a multiple of the operator itself (`delta A_O = r(sigma) O`) is independent of the source and
trace normalization (`tr(XY) = -X_I Y^I`, stage31/konishisign), because both sides carry it.

**Sign of the operator-counterterm graphs.** The absolute sign of the graphs without cut (three propagators for a
triangle) is fixed by a chain of exact checks, none of which uses the operator logs themselves: the cut graphs have
the article's printed signs (stage31/konishisign, Ward identity); the bulk 1/eps lock `div(cut) + M B_S = 0` ties the
propagator sign of graphs without cut to the cut graphs (the control with the opposite sign fails, stage31 step0);
the three-counterterm locks `M A_O - {A_S, O} = A_P` (pairs with all three terms nonzero, e.g. tr(c fhat), tr(fhat fhat))
tie A_O to A_S. Hence `O^CT_1 = A_O log(eps)` with A_O the coefficient of log(L/eps) in the graphs.

**Group factors.** The gl(2) adjoint numbers are converted with the exchange tensor: every sigma-dependent graph
through O contains a gauge line between the lines of the two letters (lines (a)-(c) of Figure gf-sigma-lines are all
in the vector block), so its colour factor is `X_A := sum_A T_A^(X) T_A^(Y)`, the product of the generators acting on
the two letters (adjoint for c, fhat; R or R-bar for phibar, psihat). On a gauge-invariant pair `X_A = -C_2`, which
is `-4` for the gl(2) adjoint (SU(2): C_2(adj) = 2N = 4 in the kappa = -tr normalization, the normalization in which the
article's Konishi coefficient reads C_2(R)). So a gl(2) coefficient n of O becomes `-(n/4) X_A` in general, i.e.
`(n/4) C_2(R)` on the gauge-invariant matter pairs. Exceptions (a matter line between the letters) are listed where they
occur (colour-split runs `opsig_*_k2vector/_k2chiral`).

**C135 (author's rule of 2026-12-02).** The author's live text uses `nabla_mu = d_mu - i g V_mu`,
`delta V = -nabla c`, `delta phi = -i g c^A t_A phi`, `s c = +(g/2) C c c`. Relative to C111 (the engines) this is
`g -> -g` in every formula: terms even in g (all g^2 and y ybar terms below, and lambdabar = -1/2 d c) are unchanged,
terms odd in g (g y, g ybar) flip sign. Checked mechanically (`scan_g_parity.py`, `out/g_parity_scan.json`): all
1253 sigma-dependent coefficients in the 46 op, (s_0 O)^CT and bulk output files are of degree 2 in g (or g^0 y ybar inside
single graphs that cancel in the sums); no term is odd in g. So **every table below holds verbatim in C135**, including
the transport U_sigma and the open-index Konishi counterterm. Where s_0 itself appears in a formula (the three-field
output of Ch6-1), it is written directly in C135: `s_0 phibar_N = +i g c^C phibar_K (t_C)^K_N`,
`s_0 psihat^L = -i g c^C (t_C)^L_K psihat^K - i sqrt2 d^L Wbar`, `s c = +(g/2) C c c`.
