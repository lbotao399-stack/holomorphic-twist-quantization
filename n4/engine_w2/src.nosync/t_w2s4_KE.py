"""gate for w2s4_KE.ke_density (b = e_0, eta = eta_w): (i) the t^1 parts of the (quad, eta_mu) cycles are linear in the numeric
injections (one extra point); (ii) parts 'a' == w2s4_eng.two_letter_c with g1 = {sK, lin_r}; (iii) part 'q0' == w2s4_KXe.kx_density_c
(quad blocks only, second generator s0(eta)); (iv) delta components nonzero."""
import json, os, time
import numpy as np
import hk2 as H
H.activate('new')
import w2eng as WE, w2s4_KE as KE, w2s4_eng as S4, w2s4_KXe as KXE, w2_run_eng6 as E6, hk2_tasks2 as T2, w2_run_eng1 as R1
OUT = os.path.join(H.OUTD, 'w2')
eta = KE.eta_w(); b = KE.BK0
R = WE.Rng(31)
p = np.asarray(R1.MOMS[1])
L = [WE.leg('AV', R.pol('AV'), p), WE.leg('lamsP', R.pol('lamsP'), -p)]
def diff(A, B, keys):
    d = 0; v = 0
    for k in keys:
        for x, y in zip(A.get(k, [(0, 0)] * 5), B.get(k, [(0, 0)] * 5)):
            d = max(d, abs(x[0] - y[0]) + abs(x[1] - y[1])); v = max(v, abs(x[0]) + abs(x[1]))
    return float(d), float(v)
out = {}
t0 = time.time()
full = KE.ke_density(L, b, eta, check_lin=True)
out['(i) linearity of the t^1 parts: max'] = full['_lin_check_max'][0][0]
dkeys = [k for k in full if k.startswith('0d')]
out['(iv) max |delta component| (eps^0)'] = float(max(abs(x[0]) + abs(x[1]) for k in dkeys for x in full[k]))
out['seconds full'] = round(time.time() - t0, 1)
gK = T2.gens_K(b); gE = E6.gens_eta(eta, 'b')
A = KE.ke_density(L, b, eta, parts=('a',))
g1 = {'0': gK['sK']}; g1.update(gK['lin'])
acc = S4.two_letter_c(L, g1, gE)
ref = S4.to_out([acc], [1])
keys = [k for k in ref]
out['(ii) parts a vs two_letter_c: max |diff|, max |value|'] = diff(A, ref, keys)
Q0 = KE.ke_density(L, b, eta, parts=('q0',))
refq = KXE.kx_density_c(L, b, GP=gE['0'], quad=True, rest=False)
out['(iii) part q0 vs kx_density_c (quad only): max |diff|, max |value|'] = diff(Q0, refq, list(refq))
out['pass'] = (out['(i) linearity of the t^1 parts: max'] == '0' and out['(iv) max |delta component| (eps^0)'] > 0
               and out['(ii) parts a vs two_letter_c: max |diff|, max |value|'][0] == 0 and out['(ii) parts a vs two_letter_c: max |diff|, max |value|'][1] > 0
               and out['(iii) part q0 vs kx_density_c (quad only): max |diff|, max |value|'][0] == 0)
out['seconds'] = round(time.time() - t0, 1)
print(json.dumps(out, indent=1), flush=True)
json.dump(out, open(os.path.join(OUT, 't_w2s4_KE.json'), 'w'), indent=1)
