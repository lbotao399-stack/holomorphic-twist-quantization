import sys, time
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import numpy as np
import hk2 as H
mode = sys.argv[1]
H.activate(mode)
OPS = __import__('os').path.join(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.dirname(__import__('os').path.abspath(__file__))), 'vendor'), 'step2', 'strict', 'operator', 'engine_a', 'src.nosync')
sys.path.insert(0, OPS)
import op_common as C, op_kern as K, op_fam as F
K._GEN_CACHE.clear()
t0 = time.time()
for gk in (('D0',), ('P', np.array([1, -2, 1, 3]))):
    out = F.bil_sector(gk)
    print(mode, gk[0], {k: C.vstr(v) for k, v in out.items()}, '%.1fs' % (time.time() - t0))
# lc kernel on the same words
q1, q2 = F.Q1, F.Q2
for name, (a, b, c, d) in (('same', (0, 1, 0, 1)), ('exch', (0, 1, 1, 0)), ('trace', (0, 0, 1, 1))):
    Xa = ('AW', F.u6(a), None); Xb = ('AW', F.u6(b), None)
    legs = [('AW', F.u6(c), q1), ('AW', F.u6(d), q2)]
    print(mode, 'lc', name, C.vstr(K.lc(Xa, Xb, legs)))
