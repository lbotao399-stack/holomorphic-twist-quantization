"""Hessian of e R/2 in Brandt (5.2) and (B.2).
Momentum letters mean the derivative symbol, with no Fourier i absorbed later.
"""
import contextlib,io
with contextlib.redirect_stdout(io.StringIO()):
    from spin import s, L, R, B, S, g, act, product, vec
G=s.diag(*g)
k,l=s.symbols('k l')
p=s.Matrix([g[m]*(k*B[m][0,0]+l*B[m][1,1])/2 for m in vec])
def vier(i,j,a,b):
    return s.Matrix(4,4,lambda m,n:g[m]*B[m][j,i]*S[n][a,b]/2)
def read(e,i,j,a,b):
    return sum(S[m][i,j]*e[m,n]*g[n]*B[n][b,a]/2 for m,n in product(vec,repeat=2))
A=vier(0,1,1,0)
D=vier(1,0,0,1)
def spin(e,p):
    h=e*G
    assert h==h.T and e.trace()==0 and e.T*G*p==s.zeros(4,1)
    def w(m,n,r):
        return (p[m]*h[n,r]-p[n]*h[m,r])/2
    return [s.Matrix(4,4,lambda n,r:g[n]*g[r]*(w(m,n,r)-w(n,r,m)+w(r,m,n)))
                 for m in vec]
def sig(o,i,j):
    return sum((S[m][i,j]*o[m] for m in vec),s.zeros(4))
for e,polar in ((A,(0,1,1,0)),(D,(1,0,0,1))):
    for indices in product(range(2),repeat=4):
        assert read(e,*indices)==int(indices==polar)
    o=spin(e,p)
    for i,j in product(range(2),repeat=2):
        left,right=act(sig(o,i,j),L),act(sig(o,i,j),R)
        assert left.subs(l,0)[1,:]==s.zeros(1,2)  # q times the spin connection
        if (i,j)!=polar[:2]:
            assert left==right==s.zeros(2)
        else:
            print("e",polar,"L",left,"R",right)
assert (p.T*G*p)[0].expand()==k*l

def mixed(e,f):
    # f carries +p and e carries -p
    w=spin(f,p)
    a=spin(e,-p)
    z=0
    for m,n in product(vec,repeat=2):
        C=p[m]*w[n]-p[n]*w[m]
        z+=((a[m]*G*w[n]-w[n]*G*a[m])[n,m])
        z-=sum(e[i,m]*C[n,i]+e[i,n]*C[i,m] for i in vec)
    return s.expand(z/2)
bulk=mixed(A,D)+mixed(D,A)
b2=act(sig(spin(A,-p),0,1),L)[0,1]
c2_1=read(D,1,0,0,1)
cotangent=s.expand(-l*b2*c2_1)
assert bulk==-k*l==cotangent
print("R/2 two placements",mixed(A,D),mixed(D,A),"total",bulk)
print("b2(-p)",b2,"c2_bar1(+p)",c2_1,"b dbar c",cotangent)
# Count every possible monomial of a local pulled-back pairing, including variations.
rows=[]
for nc,nb,nn,dh,da in product(range(7),repeat=5):
    forms=nc+nn+1
    if -nc+nb+forms+dh+da!=2: continue
    if -nc+3*nb+2*nn-forms+dh-da: continue
    rows.append((nc,nb,nn,dh,da,forms))
assert rows==[(0,0,0,1,0,1),(0,0,1,0,0,2),(1,1,0,0,0,2)]
print("c b n plus minus total exterior order, arbitrary h:",rows)
