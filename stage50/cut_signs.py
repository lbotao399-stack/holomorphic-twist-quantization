"""Component Wick order for a directed loop with exterior degree-two output."""
from itertools import product
from itertools import permutations
import sympy as s
from triangle import x,y,p
# t=1,0 for the vector-ghost and log-volume rows, respectively.
def degree(A):return int(A).bit_count()

def mul(A,B):
    if A&B:return 0
    return (-1)**int(bool(A&2 and B&1))

def Q(A,z):
    return {A^i:(-1)**(degree(A)+1)*mul(i,A^i)*z[i-1] for i in (1,2) if A&i}

def P(t,A,B,z):
    if degree(A)+degree(B)!=1:return 0
    if A:return -z[A-1]
    return (-1)**t*z[B-1]

def contact(t,A,B):
    # unit determinant for physical plus and minus derivative symbols
    z=(1,0);w=(0,1)
    return sum(k*P(t,a,B,z) for a,k in Q(A,w).items())+(-1)**(degree(A)+t)*sum(
           k*P(t,A,b,z) for b,k in Q(B,[0,-1]).items())

def vertex(t,E,A,B):
    w=t+(1-degree(E))*degree(A)+(1-degree(E)+t-degree(A))*degree(B)
    return (-1)**w*mul(E,A)*mul(E|A,B)

def signs(t,order,ext):
    i,j,k=order
    z=-(x+y)*p[i]-y*p[j]
    q=(z,z+p[i],z+p[i]+p[j])
    out=[0,0,0]
    for A in product(*([a for a in range(4) if not a&ext[k]] for k in order)):
        B=[3-a-ext[k] for k,a in zip(order,A)]
        coef=1;par=[]
        for a,b,m in zip(A,B,order):
            coef*=vertex(t,ext[m],a,b)
            par.extend([(1+degree(ext[m]))%2,(t+degree(a))%2,(1+t+degree(b))%2])
        for cut in range(3):
            term=coef
            perm=[]
            for m in (cut,(cut+1)%3,(cut+2)%3):
                n=(m-1)%3
                perm.extend([3*m+1,3*n+2])
                term*=contact(t,A[m],B[n]) if m==cut else P(t,A[m],B[n],q[m])
            perm.extend([3*order.index(k) for k in range(3)])
            odd=[j for j in perm if par[j]]
            term*=(-1)**sum(a>b for j,b in enumerate(odd) for a in odd[:j])
            out[cut]+=term
    return [s.expand(r) for r in out]
if __name__=='__main__':
    for t in (0,1):
        print("parity",t,"contact",s.Matrix(4,4,lambda a,b:contact(t,int(a),int(b))))
        checks=0
        for ext in product(range(4),repeat=3):
            if sum(degree(a) for a in ext)!=2:continue
            E=mul(ext[0],ext[1])*mul(ext[0]|ext[1],ext[2])
            E*=(-1)**sum((1-degree(k))*degree(l) for i,k in enumerate(ext) for l in ext[i+1:])
            for o in permutations(range(3)):
                actual=signs(t,o,ext)
                expect=[E*(-1)**t*a for a in (1-x-y,x,y)]
                assert actual==expect,(t,o,ext,actual,expect)
                checks+=len(actual)
        print("exterior and orientation cases",checks,"third top",signs(t,(0,1,2),(0,0,3)))
