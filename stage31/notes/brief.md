# Stage 31 — the loop-by-loop workflow for s_n (common brief)

Author's request (2026-11-29): "Define the workflow for computing s_n axiomatically in an arbitrary BV theory, loop by
loop. Make the full workflow a purely mathematical engineering problem. At each loop level
 0. Test whether the QME defect can be absorbed. Then identify all renormalization degrees of freedom at this loop level.
 1. For an operator O = O(ε), with its (n−1)-loop counterterms and regularization already computed, compute its n-loop
    regularization and renormalization. This is the same as (s_free + s_0 + … + s_{n−1}) O = (sO)(ε) and its n-loop
    counterterms.
 2. Compute the related QME defect and the {S,O}_ε (cut Feynman diagram) kernel as another contribution to s_n.
 3. Sum over all contributions to s_n and obtain s_n for all operators (never more than n+1 input letters).
 4. Identify all renormalization degrees (consistency) of redefinition of S, O and s_n.
 5. Formally solve the cohomology problem; pick the letters needed at the next level.
Test this workflow for N=1 SYM in Costello's BV formalism in the standard gauge at one and two loops."
And: "One of the most important tasks is to derive the physically clean and clear from the messy renormalization.
pAQFT's master Ward identity is similar ('regularize Δ_BV') but abstract; we are specific."

## Setting and notation (binding; as in article_rewrite/ Ch. 4 and Ch. 6)
- Heat-kernel regularization: K_t, P(ε,L) = ∫_ε^L dt Q^GF K_t, Δ_t, {,}_t; S^B_{int,ε} = S_int + Σ_k ħ^k S^CT_{int,k}(ε);
  S_{int,ε}[L] = W(P(ε,L), S^B_{int,ε}); singular/finite split of functions of ε fixed (Costello's scheme).
- Operators: O^B_ε = O + Σ_k ħ^k O^CT_k(ε); O_ε[L] = d/dJ W(P(ε,L), S^B + J O^B)|_{J=0}; O_R[L] = lim_{ε→0} O_ε[L].
- Quantum differential at scale L: ŝ_L = Q + {S[L], −}_L − ħΔ_L; ŝ_L O_R[L] = (ŝO)_R[L] defines ŝ = s_0 + ħ s_1 + …
- Cut kernel Ǩ_ε = K_ε − K_0 (article_rewrite Ch. 6, eq:check-Keps-def): one-loop and n-loop formulas
  eq:s1-master-workflow and eq:sn-recursion, s_n O = lim_{ε→0}[ŝ_{L,ε}O_ε[L] − Σ_{m<n} ħ^m (s_m O)_ε[L]]_{ħ^n, loc}.
- Standard gauge = G_0 of stage24 (Q_std of the article, Ch. 5); split gauge G_split = ΠG_0Π + q²h.
- Manuscript component action: stage23/manuscript_cubic.py; one-loop engine stage24/q1_pairs.py (all fields on all
  lines, both gauges); two-loop fan engine stage24/q2_fan.py (G_split and ΠG_0Π only); DR two-loop engine
  stage26/twoloop/ (BMHV, tr(fff), 3→2 = (N/16π²)² g³/24 ε(u,v)² [c(p1)f(p2) − f(p1)c(p2)] per face).
- Letters: c, 𝔣 (0-form of B, = linear part of f_{++} plus λ_-^‡), φ̄, Ψ = ψ_+ + i√2 F̄^‡ (stage24 README).

## Hard rules
- MEMORY (author's hard rule after a forced reboot): measure one job's peak RSS first (/usr/bin/time -l), then run at most
  2 heavy processes at once for your whole task, total ≤ 3 GB; check `memory_pressure` before launching; kill finished or
  stuck processes; never fan out 10+ processes. No `timeout` command on macOS.
- Work only inside your assigned folder under stage31/ (read anything). Do not commit or push. Do not edit stage1–30.
- Exact arithmetic where possible; for numerics state precision. Every claim in your report is either proved, computed
  (say which script/JSON), or marked open.
