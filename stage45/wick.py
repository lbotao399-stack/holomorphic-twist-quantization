"""Polarize the two chiral cubic vertices and contract all slots.

Divide every edge by exp(-epsilon q^2)/q^2, including contact and family
edges. Keep four independent momenta. No Gaussian integration here.
"""
from itertools import permutations
from lines import s,seg,t,Q,q2
from manuscript_free import source
from collections import defaultdict

d,M,G,K,P,B,R=next(seg('chiral'))
eps=s.Symbol('epsilon')
N=s.I*s.sqrt(2)
a=1-t
b=1-2*t/3
par=d['par']
mom=[None]+[s.symbols(name+'0:4') for name in ('k','r','q','l')]
square=[None]+[sum(x*x for x in m) for m in mom[1:]]
S=source.SIG
def spinor(j,h):
    return s.Matrix([sum(S[i][h,k]*mom[j][i] for i in range(4)) for k in range(2)])
plus=spinor(3,0)
minus=spinor(4,1)
up=source.EPS_UP
w=(plus.T*up*minus)[0]
Z={5:-plus[1],6:plus[0]}
pairs={}
for j in range(1,5):
    sub=dict(zip(Q,mom[j]))
    rows={'K':q2*K, 'P':P, 'B':(eps+1/q2)*B, 'R':eps*q2*R}
    for name,A in rows.items():
        for (k,m),v in A.todok().items():
            pairs[name,j,k,m]=s.factor(v).xreplace(sub)
# Contract the three terms of the linear root before multiplying other edges.
Mroot={}
for kind in ('P','K','R','B'):
    for j in range(4):
        v=sum(x.xreplace(dict(zip(Q,mom[1])))*pairs.get((kind,1,k,j),0)
              for k,x in enumerate(M[:,10]) if x)
        if s.expand(v):
            Mroot[(kind,j)]=s.factor(v)
assert set(Mroot)=={('P',2),('K',0)}
assert s.expand(Mroot['P',2]+square[1])==0 and s.expand(Mroot['K',0]-N*square[1])==0


def vertex(i,j,k,bar=False):
    # W_ijk or Wbar^ijk extracted for three distinct flavours.
    g=4*int(bar)
    for x,y,z in permutations((i,j,k)):
        if y<z:
            yield 1,((x,g+3),(y,g),(z,g))
        yield (-1)**bar,((x,g+1),(y,g+2),(z,g))

def contract(sequence,order):
    seq=list(sequence)
    val=1
    for f,j in order:
        i,k=(l for l,(n,q) in enumerate(seq) if n==j)
        m,n=seq[i][1],seq[k][1]
        v=Mroot.get((f,n),0) if j==1 else pairs.get((f,j,m,n),0)
        if not v:
            return 0,None
        # Move the two factors to the left before applying this edge.
        sign=par[m]*sum(par[u] for _,u in seq[:i])
        sign+=par[n]*(sum(par[u] for _,u in seq[:k])-par[m])
        val*=(-1)**sign*v
        seq.pop(k)
        seq.pop(i)
    return val,tuple(seq)

def choices(indices):
    ids=set(indices)
    def fill(*args):
        return args+tuple(('P',i) for i in sorted(ids-{x for k,x in args}))
    yield 'plain',fill()
    for i in indices:
        yield 'K',fill(('K',i))
        yield 'B',fill(('B',i))
        yield 'R'+str(i),fill(('R',i))
        for j in indices:
            if i!=j:
                yield 'KB'+str(i)+str(j),fill(('K',i),('B',j))

def full(y):
    raw=defaultdict(int)
    # The parity of M psi_- dual is the parity of its phi dual term.
    O=((1,8),(2,4),(4,y))
    for i,W in vertex(1,2,3):
        for j,Wb in vertex(3,4,5,True):
            for name,order in choices((1,2,3,4)):
                n,out=contract(O+W+Wb,order)
                if out:
                    assert len(out)==1 and out[0][0]==5
                    raw[name,out[0][1]]+=i*j*n
    return raw

def check(y):
    # q^2 = square[3], l^2 = square[4]. K and B contributions are independent.
    H1,H2,H3,H4=square[1:]
    model={}
    if y==0:
        model['K',4]=-N*a**2*b*H1*H3
    else:
        model['KB14',4]=-a*b*H1*H3*(1+eps*H4)
        for slot,z in Z.items():
            model['B',slot]=N*a*b*H1*(1+eps*H4)*z/2
    for slot,z in (Z.items() if not y else [(4,w)]):
        model['plain',slot]=a*a*b*H1*z
        model['R2',slot]=eps*H2*a*b*H1*z
        model['R3',slot]=eps*H3*2*a**2*H1*z/3
        model['R4',slot]=eps*H4*a*b*H1*z
        model['KB12',slot]=-a*b*H1*z*(1+eps*H2)
        model['KB13',slot]=-2*a**2*H1*z*(1+eps*H3)/3
    actual=full(y)
    for key in set(model)|set(actual):
        assert s.factor_terms(actual.get(key,0)-model.get(key,0)).expand()==0,(key,actual.get(key,0),s.factor(model.get(key,0)))
    print("field 4",d['names'][y],"components",len(actual),"rows",sorted(set(k[0] for k in actual)))

if __name__=='__main__':
    check(0)
    check(2)
    M4=M.xreplace(dict(zip(Q,mom[4])))
    assert M4[2,0]==-N and M4[:,2].is_zero_matrix
    dsum=dict(zip(Q,[i+j for i,j in zip(mom[3],mom[4])]))
    mz=sum(M[4,j].xreplace(dsum)*v for j,v in Z.items())
    assert s.expand(mz-N*(w-square[3]))==0
    print("M Z(q) = i sqrt(2) (q_+ wedge l_- - q^2) bar_phi_5")
