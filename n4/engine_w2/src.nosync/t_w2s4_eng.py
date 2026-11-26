"""gate for w2s4_eng: central-difference drivers == five-point Lagrange drivers of w2_run_eng6 (exact equality of the
canonical data, both orders in eps), on (Delta, eta) [two_letter, FER sector] and (eta+, eta-) [two_letter + s2_part, BOS sector]."""
import json, os, time
import numpy as np
import hk2 as H
H.activate('new')
import w2eng as WE, w2_run_eng6 as E6, w2s4_eng as S4, w2_run_eng1 as R1, w2_run_eng2 as R2_
SA, SO = H.SA, H.SO
OUT = os.path.join(H.OUTD, 'w2')


def cmp(accA, accB, what):
    """accA: {w: dens} (new), accB: {w: dens} (old); max |difference| (exact Fractions) and max |value|"""
    dmax = 0; vmax = 0
    for w in what:
        A, B = accA[w], accB[w]
        pairs = [(A['a'], B['a'])] + [(A['b'][m], B['b'][m]) for m in range(4)] + [(A['g'][k], B['g'][k]) for k in A['g']]
        for x, y in pairs:
            for (xr, xi), (yr, yi) in zip(x, y):
                dmax = max(dmax, abs(xr - yr) + abs(xi - yi)); vmax = max(vmax, abs(xr) + abs(xi))
    return float(dmax), float(vmax)


R = WE.Rng(5)
out = {}
eta = np.asarray(R2_.ETA['P1']); etab = np.asarray(R2_.ETA['M1'])
# (i) (Delta, eta), sector (AW, lamsP)
p = np.array(R1.MOMS[1])
L = [WE.leg('AW', R.pol('AW'), p), WE.leg('lamsP', R.pol('lamsP'), -p)]
gD, gE = S4.gens_delta(), E6.gens_eta(eta, 'b')
t0 = time.time(); new = S4.two_letter_c(L, gD, gE); tn = time.time() - t0
t0 = time.time(); old = {w: E6.two_letter(L, gD, gE, w) for w in S4.WHAT}; to = time.time() - t0
d, v = cmp(new, old, S4.WHAT)
out['(Delta,eta) two_letter (AW,lamsP)'] = {'max |new - old|': d, 'max |value|': v, 'seconds new': round(tn, 1), 'seconds old': round(to, 1)}
print(out, flush=True)
# (ii) (eta+, eta-), sector (AW, AsW): s2 part and two-letter
L = [WE.leg('AW', R.pol('AW'), p), WE.leg('AsW', R.pol('AsW'), -p)]
t0 = time.time(); new = S4.s2_part_c(L, eta, etab); tn = time.time() - t0
t0 = time.time(); old = {w: E6.s2_part(L, eta, etab, w) for w in S4.WHAT}; to = time.time() - t0
d, v = cmp(new, old, S4.WHAT)
out['(eta+,eta-) s2_part (AW,AsW)'] = {'max |new - old|': d, 'max |value|': v, 'seconds new': round(tn, 1), 'seconds old': round(to, 1)}
print(out, flush=True)
g1, g2 = E6.gens_eta(eta, 'a'), E6.gens_eta(etab, 'b')
t0 = time.time(); new = S4.two_letter_c(L, g1, g2); tn = time.time() - t0
t0 = time.time(); old = {w: E6.two_letter(L, g1, g2, w) for w in S4.WHAT}; to = time.time() - t0
d, v = cmp(new, old, S4.WHAT)
out['(eta+,eta-) two_letter (AW,AsW)'] = {'max |new - old|': d, 'max |value|': v, 'seconds new': round(tn, 1), 'seconds old': round(to, 1)}
out['pass'] = all(x['max |new - old|'] == 0 and x['max |value|'] > 0 for k, x in out.items() if isinstance(x, dict))
print(json.dumps(out, indent=1), flush=True)
json.dump(out, open(os.path.join(OUT, 't_w2s4_eng.json'), 'w'), indent=1)
