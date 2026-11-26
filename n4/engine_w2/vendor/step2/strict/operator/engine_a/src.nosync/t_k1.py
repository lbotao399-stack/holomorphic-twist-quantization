import time, numpy as np
from fractions import Fraction
import op_common as C, op_kern as K
I6=np.eye(6,dtype=int)
q1 = np.array([1,0,2,-1]); q2 = np.array([0,1,-1,1])
def kern(I,J,Kk,L, gk, f=K.ups):
    Xa=('AW',I6[I],None); Xb=('AW',I6[J],None)
    tot=C.vzero(); lct=C.vzero(); ct=C.vzero()
    for (pk,qa),(pl,qb) in [((Kk,q1),(L,q2)),((L,q2),(Kk,q1))]:
        legs=[('AW',I6[pk],qa),('AW',I6[pl],qb)]
        c, t, parts = K.composite(gk, Xa, Xb, legs)
        tot=C.vadd(tot,t['fin']); ct=C.vadd(ct,c['fin'])
        lct=C.vadd(lct, K.lc(Xa,Xb,legs))
    return tot, ct, lct
t0=time.time()
for comp in [(0,1,0,1),(0,0,1,1),(0,0,0,0)]:
    u,c,l = kern(*comp, ('D0',))
    print('D0',comp, C.vstr(u), '| C0', C.vstr(c), '| lc', C.vstr(l), '| 4lc+C0', C.vstr(C.vadd(c, C.vscale(l,(Fraction(4),0)))))
for comp in [(0,1,0,1)]:
    u,c,l = kern(*comp, ('P', np.array([1,0,0,0])))
    print('P0',comp, C.vstr(u), '| C', C.vstr(c))
Om=np.zeros((4,4)); Om[0,1]=1; Om[1,0]=-1; Om[2,3]=2; Om[3,2]=-2
u,c,l = kern(0,1,0,1, ('M0',Om)); print('M0', C.vstr(u), C.vstr(c))
Rm=np.zeros((6,6)); Rm[0,1]=1; Rm[1,0]=-1
for comp in [(0,1,0,1),(0,0,1,0),(0,2,1,2)]:
    u,c,l = kern(*comp, ('R',Rm)); print('R',comp, C.vstr(u), C.vstr(c))
print('t', time.time()-t0)
