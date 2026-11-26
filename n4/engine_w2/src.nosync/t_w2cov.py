import time, numpy as np
import hk2 as H; H.activate('new')
import w2cov as WC, w2dens as D
t0=time.time()
C = WC.K_dir_cands(np.array([1,-1,2,1]))
from collections import Counter
cnt = Counter()
for k in C:
    sec = k.split('|')[0]
    deg = max((len(m) for m in C[k].d), default=0)
    cnt[(sec, deg)] += 1
for k,v in sorted(cnt.items()): print(k, v)
print('total', len(C), '%.1f s' % (time.time()-t0))
