import json, numpy as np
from fractions import Fraction
import op_common as C, op_kern as K
for g,pairf in [('D0','lamP-lamP'),('D0','lamP-lamM'),('D0','c-AsW'),('D0','AV-AV'),('P','AV-AV'),('P','c-AsV')]:
    d=json.load(open('../out.nosync/tables/%s_n0_%s.json'%(g,pairf)))
    for r in d['rows']:
        if Fraction(r['D'])<2: continue
        dat=r['data']
        za=np.array([complex(x) for x in dat['zeta_a']]); zb=np.array([complex(x) for x in dat['zeta_b']])
        legs=[(l[0], np.array([complex(x) for x in l[1]]), np.array(l[2])) for l in dat['legs']]
        Xa=(r['pair'][0],za,None); Xb=(r['pair'][1],zb,None)
        D=Fraction(r['D'])
        out=[]
        for m in range(1,int(D//2)+1):
            out.append((m, C.vstr(K.ct(Xa,Xb,legs,m)), C.vstr(K.lc(Xa,Xb,legs))))
        print(g, r['pair'], r['leg_set'], 'D', r['D'], out, 'pole', r['poles'])
