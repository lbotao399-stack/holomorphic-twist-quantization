## Files and how to reproduce

| file | role | output |
|---|---|---|
| `sigma_free.py` | the family in the engines' Psi_1 coordinates: G_sigma, d_susy matrix, all identities | `out/sigma_free.json` |
| `sigma_engine.py` | engine extension: DATA keys `Gs, G0p, dG, E, M0, Dl`; d_susy two-point vertex functional; generic one-loop `chain` (memoized); validation | `out/engine_checks.json` |
| `op_sigma.py X dX Y dY matter` | sigma-dependent graphs through tr(X Y) (classes D: E-lines, I: d_susy insertions), unmarked + cut, triangles + quartic + 2->1 bubbles; `--fullcheck`, `--checkzero`, colour splits `--k2=vector|chiral`, `--q=...`; options for other colour embeddings and open-colour operators (used by cr_sigma.py); low-memory env switches `OPSIG_CCLEAR`, `OPSIG_NOCACHE`, `OPSIG_CLEARV` | `out/opsig_*.json` |
| `bulk_sigma.py matter` | sigma-dependent bulk bubbles (A_S, B_S, defect) | `out/bulksig_matter.json` |
| `bulk_post.py` | local primitive delta F_1 of the defect (holomorphic Koszul step) | `out/bulkpost_matter.json` |
| `s0ct_sigma.py X dX Y dY matter [--cut]` | sigma-dependent (s_0 O)^CT | `out/s0sig_*.json` |
| `base_runs.py` | standard-gauge base runs for the gaugino pairs with the unchanged stage31 scripts | `out/base/op_*.json, s0ct_*.json` |
| `holo_exact.py` | exactness with local primitives (engine homotopy K + Koszul homotopy of D_H) | - |
| `analysis_sigma.py` | assembly: locks (L),(D),(dL),(dD), closure (Z), class (C),(C'), transport (U) | `out/analysis_sigma.json` |
| `log_structure.py`, `decompose_logs.py` | sigma-log per pair: multiple of O, class form, mixing | `out/log_structure.json` |
| `opbasis.py`, `transport_fit.py "X:dX:Y:dY"` | named two-field operators; fit of U_sigma and of the log mixing | `out/transport_fit_*.json` |
| `cr_sigma.py X dX Y dY fund` | op_sigma with the complex-representation embedding of ../complex_rep (group-factor check) | `out/opsig_*_u2fund.json` |
| `logs_table.py`, `make_tables.py`, `summarize.py` | tables | `out/logs_table.json`, `tab_*.tex` |
| `assemble_readme.py` | concatenates the README parts | `README.md` |
| `ch61_open.py` | audit Ch6-1: open-index Konishi checks and tensor fit | `out/ch61_open.json`, `tab_open_konishi.tex` |
| `run_open.sh` | queue of the open-index runs (bash; one engine process at a time) | `out/run_open.log` |
| `konishi_sign_check.py` | hand check (no engine) of the sign of the Konishi gluon-exchange integrand | stdout |
| `run_bb.sh`, `merge_parts.py` | fhat fhat in the low-memory mode: one colour configuration per process, outputs summed | `out/bb_parts/`, `out/opsig_b_b_matter.json` |
| `closure_nonclosed.py b_b` | closure of the sigma-part with s_1(s_0 O) on the non-closed fhat fhat | `out/closure_b_b.json` |
| `scan_g_parity.py` | C135 check: no sigma-dependent coefficient odd in g | `out/g_parity_scan.json` |
| `ch6_1.tex` | LaTeX fragment for audit Ch6-1 (subsection, figure, proposition, table) | in `gauge_family.pdf` |
| `run_all.sh` | one engine process at a time, `/usr/bin/time -l` | `out/*.log, out/*.time` |
| `gauge_family.tex` (+ `body_*.tex`, `fig_sigma_lines.tex`, `tab_*.tex`, `preamble.tex`, `article_main.aux`) | LaTeX draft in the article's style, cross-references resolved against the article (xr-hyper) | `gauge_family.pdf` |

Order: `python3 sigma_free.py; python3 sigma_engine.py; ./run_all.sh bulk:matter op:... s0:... base_op:... base_s0:...;
python3 bulk_post.py; python3 analysis_sigma.py; python3 logs_table.py; python3 make_tables.py; latexmk -pdf gauge_family.tex`.
