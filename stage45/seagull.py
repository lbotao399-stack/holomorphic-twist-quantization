"""Nonabelian quartic topology only. Both gauge segments."""
from lines import s,seg,t,check
from parallel import integral
from sympy.physics.matrices import msigma
x,y,g,p2=s.symbols('x y g p2')
T1=msigma(1)/s.sqrt(2)
T2=msigma(2)/s.sqrt(2)
assert s.trace(T1*T1)==s.trace(T2*T2)==1 and s.trace(T1*T2)==0
V={0:x*T1,1:y*T2,2:s.zeros(2),3:s.zeros(2)}
S4=-g**2*sum(s.trace((V[i]*V[j]-V[j]*V[i])**2) for i in V for j in V)/4
vertex=S4.diff(x,2).diff(y,2)
assert vertex==4*g**2
print("d_x^2 d_y^2 quartic vertex",vertex)
for leg,(d,M,G,K,P,B,R) in enumerate(seg('vector')):
    w=1-t if leg==0 else s.Integer(0)
    check(P[:4,:4]-w*s.eye(4))
    check(B[:4,:4])
    check(K[:4,:4])
    check(K[12:16,:4]+s.eye(4))
    check(R[:4,:4]+w.diff(t)*s.eye(4))
    s2=s.factor(vertex*K[12,0]*P[0,0]*P[1,1]*p2**2*integral(2,4,1)/2)
    u2=s.factor(vertex*3*R[0,0]*P[0,0]*P[1,1]*(-p2)*integral(2,3,1))
    assert s.expand(s2+11*g**2*w**2*p2**2/54)==0
    assert s.expand(u2+2*g**2*w**2*p2)==0
    print("segment",leg+1,"one dual, s2",s2,"no dual, u2",u2)
print("integrated u2 of this topology",-2*g**2*p2/3)
