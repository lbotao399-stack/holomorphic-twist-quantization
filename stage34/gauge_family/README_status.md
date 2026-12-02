## Status log (filled while the runs proceed)

* sigma_free.py: all checks pass (out/sigma_free.json).
* sigma_engine.py checks: d_susy vertex functional = matrix Delta on all 40 generators; chain == MK.triangle.
* op_sigma.py --fullcheck (g_be, gauge): triangle(G_sigma) - triangle(G0) = sum of dG combinations (log and finite).
* Chain memoization (2026-12-02): identical results on tr(c phibar) with and without the cache.
* bulk_sigma.py + bulk_post.py: delta O_1 M-closed, class 0, local primitive delta F; delta B_S = 0; M delta A_S = 0 and
  delta A_S = M(Xi) with Xi local (out/bulk_AS_primitive.json).
* holo_exact sanity: an M-exact input M(F) (F local) gives class 0 with the exact identity; the standard-gauge class
  `c(p1) c(p2) (k_{1,+.+}k_{2,+.-} - k_{1,+.-}k_{2,+.+})` is M-closed and is returned as a nonzero class.
* Pairs analysed with all checks passing (both W = 0 and y, ybar): tr(c c), tr(phibar phibar), tr(phibar psihat)
  (Konishi), tr(psihat psihat), tr(c phibar). On these, s_1 is sigma-independent (U = 0), (s_0 O)^CT and {A_S, O} are
  sigma-independent, and the only sigma-dependence is the multiplicative operator log r(sigma) O.
* tr(c fhat): delta A_O = 4(1 - sigma^2) O + 4 sqrt2 (1 - sigma) tr(phibar psihat) + i(sigma^2 - 1) tr(V_+ d_+ c);
  delta s_1 != 0, M-closed, class 0, U_sigma = tr(V_+ d c), tr((d.V_+) c), tr(V_+ lbar) with rational, log(3/2),
  log(4/3) coefficients (transport_fit).
* 2026-12-02 03:20: a local WIP commit made outside this agent (4d92bd4, "C123-C136 polish ... stage34 ...") included
  the files of this folder and rewrote the working tree (all mtimes 03:20). Contents were unchanged, but the running
  queue's log `out/run_main2.log` and the stdout/`time` files of the job running at that moment (op f^ phibar) were
  replaced, so the peak RSS of that job is not recorded. Nothing was committed by this agent.
* f^ phibar: all checks pass; delta A_O = 4(1 - sigma) O + i(sigma - 1) tr(V_+ d_+ phibar) (gl(2), engine units);
  U_sigma = (sigma - 1)[tr(V_+ d phibar), tr((d.V_+) phibar)] with rational and log(3/2) parts.
* f^ psihat_+: all checks pass; no sigma-dependent log (delta A_O = 0), delta A_P = 0, delta {A_S, O} = 0; delta s_1 != 0
  (rational and log(3/2)), class 0, U_sigma = (i/6)(sigma - 1) tr((d.V_+) psihat_+) [rational]
  - i(sigma - 1) tr((d.V_+) psihat_+) [log(3/2)], with psihat_+ = psi_+ + i sqrt2 Fbar^dd (engine components).
  op 1346 s / 816 MB, s0 359 s / 117 MB.
* Complex representation (cr_sigma.py): op_sigma with the field filter of ../complex_rep/cr_engine.py (gl(2) with
  R = 2 + 2bar + 1 inside gl(3)), queued after the derivative runs, for tr(phibar psihat_+) and tr(phibar phibar) on the
  fundamental component; prediction from the exchange tensor: one half of the adjoint coefficient.
* D_{+1}c fhat: all checks pass (op 5155 s / 1.37 GB peak, s0 359 s / 120 MB); delta A_O = (1 - sigma^2)/2 C_2 O
  + mixing into tr((D_{+1}phibar) psihat_+) and tr(V_+ d D_{+1}c); U_sigma log parts named, rational part as a local
  primitive in components.
* Konishi tower (gauge theory): tr(D_{+1}phibar psihat): r = (1 - sigma)/2; tr(phibar D_{+1}psihat): r = 1 - sigma plus
  (1 - sigma)/2 C_2 tr(D_{+1}phibar psihat); all checks pass; their sum D_{+1}O_Kon has r = 1 - sigma as O_Kon.
* Ch6-1 open-index runs (gl(2), R = 2 + 2bar + 1): 4 op + 4 s0 runs, 16-115 s each, <= 79 MB; alpha = 0,
  beta = 1 - sigma, everything else sigma-free. (A first attempt of this queue failed in 7 s per run because zsh
  does not split an unquoted variable into words; rerun with `run_open.sh`.)
* fhat fhat: s0 done (510 s, 210 MB; delta A_P = 0, the D and I classes cancel). The op run with full memoization
  reached 1.5 GB in its second colour configuration and was stopped (memory rule); rerun in the low-memory mode
  (chain memo cleared per graph family).
* fhat fhat (low-memory mode, 16 single-configuration processes, peak 962 MB, heavy configurations 860 s each,
  merged with merge_parts.py): delta A_O = 0, delta B_O = 0, delta A_P = 0, delta {A_S, O} = 0; the locks (L), (D),
  (dL), (dD) hold. delta s_1 O != 0 (rational and log(3/2), 20 terms each) and is not M-closed by itself: fhat fhat is
  the one pair where the sigma-part of s_1(s_0 O) on two fields is nonzero (cut bubbles of P = s_0 O with a d_susy
  insertion, 8 terms; s0ct_sigma.py --cut, 603 s, 238 MB), and closure_nonclosed.py verifies exactly
  `M delta s_1 O + delta s_1(s_0 O) = 0` in every part (the opposite sign fails). Its transport therefore needs U on
  the three-letter operator s_0 O, which is outside the two-field engines: open.
