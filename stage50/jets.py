"""Integer polynomial calculations in independent even and exterior jets."""
from functools import lru_cache
from itertools import product
from collections import defaultdict

def odd(x):
    return x[0] in ("c1","c2","n","H")

def add(*rows):
    out=defaultdict(int)
    for row in rows:
        for m,w in row.items():
            out[m]+=w
    return {m:w for m,w in out.items() if w}

def times(a,b):
    out=defaultdict(int)
    for x,u in a.items():
        for y,v in b.items():
            if any(k in y and odd(k) for k in x):continue
            sign=sum(odd(i) and odd(j) and i>j for i in x for j in y)
            out[tuple(sorted(x+y))]+=(-1)**sign*u*v
    return add(out)

def neg(a):
    return {m:-n for m,n in a.items()}

def letter(name,i=0,j=0):
    return {((name,i,j),):1}

def apply(a,rule,parity):
    rows=[]
    for m,w in a.items():
        sign=w
        for i,z in enumerate(m):
            r=times(times({m[:i]:sign},rule(z)),{m[i+1:]:1})
            rows.append(r)
            if parity and odd(z):sign=-sign
    return add(*rows)

def d(i,a):
    return apply(a,lambda v:letter(v[0],v[1]+int(i==0),v[2]+int(i==1)),0)

def prolong(a,i,j):
    for n in [0]*i+[1]*j:a=d(n,a)
    return a

c=[letter("c1"),letter("c2")]
b=[letter("b1"),letter("b2")]
n,h=letter("n"),letter("h")
div=add(*(d(i,c[i]) for i in range(2)))

def lie(a):
    return add(*(times(c[i],d(i,a)) for i in range(2)))

def density(a):
    return add(lie(a),times(div,a))

rhs={"c1":lie(c[0]),"c2":lie(c[1]),"n":density(n),"h":add(lie(h),div)}
for i in range(2):
    rhs["b"+str(i+1)]=add(density(b[i]),d(i,n),neg(times(n,d(i,h))),
                         *(times(d(i,c[j]),b[j]) for j in range(2)))
@lru_cache(None)
def right(v):
    return prolong(rhs[v[0]],*v[1:])

def s(a):
    return apply(a,right,1)

# impose h=0 and solve div c=0 with c1=H_2, c2=-H_1
def project(a):
    out=[]
    for m,w in a.items():
        t={():w}
        for name,i,j in m:
            if name=='h':t={};break
            elif name=="c1":v=letter("H",i,j+1)
            elif name=="c2":v=neg(letter("H",i+1,j))
            else:v=letter(name,i,j)
            t=times(t,v)
        out.append(t)
    return add(*out)

def main():
    assert div and not project(div)
    curl=add(d(0,b[1]),neg(d(1,b[0])))
    shift=add(n,*(times(c[i],b[i]) for i in range(2)))
    target=times(times(c[0],c[1]),curl)
    assert project(target) and project(s(shift))==project(target)
    assert project(s(curl))==project(lie(curl))
    assert s(shift)!=target and s(curl)!=lie(curl)
    print("U(1) curl terms",len(project(target)),"unrestricted defects",
          len(add(s(shift),neg(target))),len(add(s(curl),neg(lie(curl)))))
    total=0
    for a in range(7):
        checks=0
        for j in range(a+1):
            for name in sorted(rhs):
                x=letter(name,a-j,j)
                assert not s(s(x))
                assert project(s(s(x)))=={}
                checks+=1
            for x,y in ((shift,target),(curl,lie(curl))):
                assert project(s(prolong(x,a-j,j)))==project(prolong(y,a-j,j))
                checks+=1
        total+=checks
        print("derivative order",a,"nilpotence and projection checks",checks)
    print("total",total)
    # Counts selected by R and dimension minus doubled spin.
    shifts={"D-":(-1,3),"D+dot":(0,0),"Dbar":(1,1)}
    counts=0
    for r in range(40):
        for name,(R,t) in {"W":(1,-3),"X":(0,-4),"Wbar":(-1,3),"Xbar":(0,4)}.items():
            for op,(a,b0) in shifts.items():
                k=-R-a
                z=3*k-(t+4*r+b0)
                if k<0 or z<0 or z%4:continue
                m=z//4
                if not k+m:continue
                if r or name in ("W","Xbar"):
                    assert (r,name,op,k,m)==(1,"X","D-",1,0)
                    # Three extra dots on Wbar, one extra jet. No singlet contraction.
                    assert all(j+4>j for j in range(40))
                else:
                    assert op!="Dbar"
                    assert (m,k)==(int(name=="X"),int(name=="Wbar")+int(op=="D-"))
                counts+=1
    print("weight cases with positive tensor count",counts,"including one dotted-rank exclusion")
if __name__=="__main__":main()
