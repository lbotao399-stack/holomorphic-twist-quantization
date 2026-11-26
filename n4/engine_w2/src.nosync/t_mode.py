import sys
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import numpy as np
import hk2 as H
H.activate('new')
import hk2mode as HM
p = np.array([1, 2, -1, 1])
for gf in ('old', 'new'):
    mm = HM.MM56(p, gf)
    names = ['AAs', 'lsl', 'csc', 'dsAdsA', 'dAdA', 'ldl', 'dcAs'] + (['cbscb', 'cbdsA', 'AVdcb', 'cbscbs', 'cbsdsA', 'dcdcb'] if gf == 'new' else [])
    allok = True
    for nm in names:
        F = mm.named(nm)
        QQ = mm.Q(mm.Q(F))
        if QQ.t:
            allok = False; print(gf, 'Q^2 != 0 on', nm)
    print(gf, 'Q^2 = 0 on all test functionals:', allok)
    # Q S_free = 0 ?
    print(gf, 'Q S_free = 0:', not mm.Q(mm.Sfree).t)
# values: Q int(cbar^*, cbar) on legs (cbar^*, cbar^*), (cbar^*, A_V), (c, cbar) ...
mm = HM.MM56(p, 'new')
F = mm.named('cbscb')
QF = mm.Q(F)
a = np.array([1, 0, 2, -1, 0, 0, 0, 0, 0, 0], dtype=complex)
for legs in ([('cbs', [1]), ('cbs', [1])], [('cbs', [1]), ('A', a)], [('c', [1]), ('cb', [1])], [('cb', [1]), ('cbs', [1])]):
    print('Q int(cbs,cb) on', [l[0] for l in legs], mm.value(QF, legs))
G = mm.named('cbdsA')
QG = mm.Q(G)
for legs in ([('cbs', [1]), ('A', a)], [('A', a), ('A', a)], [('c', [1]), ('cb', [1])]):
    print('Q int(cb,d*A) on', [l[0] for l in legs], mm.value(QG, legs))
