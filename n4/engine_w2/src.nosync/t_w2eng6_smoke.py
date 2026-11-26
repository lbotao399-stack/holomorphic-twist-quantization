"""smoke test + regression for w2cyc / w2_run_eng6: (i) cycle_sum2 with injection at gen 0 only == sa_core.cycle_sum (r1 at gens[0]);
(ii) timing of one (eta+, eta-) configuration."""
import time, numpy as np
import hk2 as H
H.activate('new')
import w2cyc as CY, w2_run_eng6 as E6, w2_run_eng1 as R1, w2_run_eng2 as R2_
SA, SO = H.SA, H.SO
I4 = np.eye(4, dtype=int)
p = np.array(R1.MOMS[0])
L = [SA.leg('AW', np.asarray(H.E.BASIS['AW'][1], dtype=complex), p), SA.leg('AsW', np.asarray(H.E.BASIS['AsW'][1], dtype=complex), -p)]
g1, g2 = E6.gens_eta(R2_.ETA['P1'], 'a'), E6.gens_eta(R2_.ETA['M1'], 'b')
L2 = CY.legs_shift(L, r1=I4[1])
a = SA.cycle_sum(L2, [g1[1], g2['0']], slotnames=['x1', 'x2'], r1=I4[1], what=('fin',))
b = CY.cycle_sum2(L2, [g1[1], g2['0']], slotnames=['x1', 'x2'], inj={0: (None, I4[1])}, what=('fin',))
ra = [E6.red(a, 'fin', t) for t in (0, 1)]; rb = [E6.red(b, 'fin', t) for t in (0, 1)]
print('regression gen-0 injection equal:', ra == rb, ra)
t0 = time.time()
v = E6.pair_etaeta(L, R2_.ETA['P1'], R2_.ETA['M1'], what=('fin',))
print('one config (A_perp, A_perp^*), fin only: %.1f s' % (time.time() - t0))
print({k: v[k] for k in ('0', '0b0', '0g00', '0g01')})
