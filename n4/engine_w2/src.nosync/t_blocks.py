import sys, time
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
t0 = time.time()
import hk2 as H
import numpy as np
H.activate("new"); B = H.blocks56()
print('build', time.time() - t0, len(B['I']), len(B['IPsi']))
old = H.E.blocks()['cub']
bad = 0
for key, (h0, Hb, Hj, Hl) in old.items():
    n = B['I'].get(key)
    assert n is not None, key
    for a, b in zip([h0] + Hb + Hj + Hl, [n[0]] + n[1] + n[2] + n[3]):
        if not np.array_equal(H.emb(a), b):
            bad += 1
print('old keys', len(old), 'I keys', sorted(set(B['I']) - set(old)), 'mismatch', bad)
# IPsi vs I: differences
for key in sorted(B['IPsi']):
    n = B['IPsi'][key]; o = B['I'].get(key)
    if o is None:
        print('new key', key); continue
    diff = sum(np.abs(a - b).sum() for a, b in zip([n[0]] + n[1] + n[2] + n[3], [o[0]] + o[1] + o[2] + o[3]))
    if diff:
        print('changed', key, diff)
# j-trick check: cb row of Hj_mu = -i h0[As_mu,:], cb col of Hl_mu = -i h0[:,As_mu]
ok = True
As = H.OFS['As']
for key, n in B['IPsi'].items():
    if key[0] == 'cb':
        continue
    h0, Hb, Hj, Hl = n
    for mu in range(4):
        r_pred = -1j * h0[As + mu, :H.NS54]
        c_pred = -1j * h0[:H.NS54, As + mu]
        if not np.array_equal(Hj[mu][H.CB, :H.NS54], r_pred) or not np.array_equal(Hl[mu][:H.NS54, H.CB], c_pred):
            ok = False; print('jtrick fail', key, mu)
    if np.any(h0[H.CB]) or np.any(h0[:, H.CB]):
        ok = False; print('h0 cb nonzero', key)
# external cb leg: = sum_mu (-i p_mu) block(As, mu) at p
for p in (np.array([1, -2, 0, 3]), np.array([2, 1, -1, 1])):
    a = H.STATE.update(mode='new')
    blk = H.cubic_full56('cb', np.array([1]), p)
    pol = np.zeros(10, complex); pol[:4] = -1j * p
    H.STATE['mode'] = 'old'
    ref = H.cubic_full56('AsV', pol, p)
    H.STATE['mode'] = 'new'
    okp = np.array_equal(blk.h0[:54, :54], ref.h0[:54, :54]) and all(np.array_equal(x[:54, :54], y[:54, :54]) for x, y in zip(blk.Hj + blk.Hl, ref.Hj + ref.Hl))
    print('external cb = -i p . As:', okp)
    ok = ok and okp
print('jtrick', ok)
