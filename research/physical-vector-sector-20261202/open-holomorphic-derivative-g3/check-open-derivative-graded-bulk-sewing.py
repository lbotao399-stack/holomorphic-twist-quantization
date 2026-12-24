#!/usr/bin/env python3
"""Check the graded tree sewing and compare the finite active-shape contrast."""
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from itertools import permutations, product
from pathlib import Path
import argparse
import math
import re
import numpy as np
import sympy as S

d=Path(__file__).resolve().parent
J=SourceFileLoader("assembly",str(d/"check-open-derivative-barred-ward-assembly.py")).load_module()
R=SourceFileLoader("ring",str(d/"replay-open-derivative-barred-partners.py")).load_module()
L,M=J.G.L,R.F.MD
f=J.U.bracket
def color(t,perm,col):
    fixed={"A":3,"B":8}
    for j,slot in enumerate(t.slots):
        fixed[slot.col]=col[perm[j]]
    unknown=sorted({i for x in t.colour for i in (x[1:] if x[0]=="d" else x)}-fixed.keys())
    assert len(unknown)<4
    val=0
    for axes in product(range(1,9),repeat=len(unknown)):
        z=fixed|dict(zip(unknown,axes))
        # Tree free metric links actual components, so a same-color
        # letter is read once, without rescaling the external eighth axis.
        term=1
        for x in t.colour:
            if x[0]=="d":
                term*=int(z[x[1]]==z[x[2]])
            else:
                term*=f(*(z[i] for i in x))
        for c in axes:
            if c==8:
                term=S.Rational(term)/3
        val+=term
    return val

def source(anti,mom,pol,col,kinds,order):
    data=[]
    for subtype,v in R.F.relative_sources(anti).items():
        total=0j
        for t in v.terms:
            if len(t.slots)!=len(kinds) or t.order!=order:
                continue
            for perm in permutations(range(len(kinds))):
                if any(slot.f!=kinds[perm[i]] for i,slot in enumerate(t.slots)):
                    continue
                ck=color(t,perm,col)
                if not ck:
                    continue
                a=t.tensor
                for i,slot in enumerate(t.slots):
                    val=pol[perm[i]]
                    a=np.tensordot(a,val,axes=(0,0)) if slot.axis() else a*val
                for n in t.mom_slots:
                    a=np.tensordot(a,mom[perm[n]],axes=(0,0))
                total+=a*float(ck)
        data.append((subtype,L.num(total)))
    return dict(data)

def tree(s):
    q,p1,p2=map(np.array,((1,s,2,2*s),(0,1,0,2),(1,-1,1,0)))
    mom=(q,p1,p2)
    pol2=np.array((1,0,0,1))
    rigid=M.QV_bar_spinor()[:,2]
    qspin=L.A4@q
    pspin=L.A4@p1
    E=L.num(pspin[1])
    assert E==1
    beta=L.num(qspin[1])
    tree_V=source(False,mom,(rigid,p1,pol2),(2,1,8),("V","V","V"),1)
    tree_D=source(True,mom,(complex(beta),p1,pol2),(2,1,8),("D","V","V"),1)
    tree_E=source(True,(q+p1,p2),(-1j*complex(E),pol2),(3,8),("D","V"),0)
    # Compare the actual source variations in the tree identity. The
    # outgoing curvature product is zero since the first vector is longitudinal.
    assert sum(tree_V.values())+sum(tree_D.values())+sum(tree_E.values())==0,(s,tree_V,tree_D,tree_E)
    Q=L.num((qspin[0]+pspin[0]-(L.A4@p2)[0])*((L.A4@p2)[1]*(L.A4@pol2)[0]-(L.A4@p2)[0]*(L.A4@pol2)[1])/2)
    assert tree_E=={"connection":0,"partial":Q},(s,tree_E,Q)
    # The two-point vector-antifield coefficient is ordered V‡, then λ.
    # The action's order is R V‡, so the ordered tree coefficient has a minus.
    tree_rigid=-(L.MINV.T@rigid)[3]
    assert L.num(tree_rigid)==-1
    # Euler derivative of the quadratic kinetic action, using the
    # tree equation q_+dot2 for the selected physical component.
    kinetic_matrix=1j*sum((q[j]*(M.C4@M.GAM[j]) for j in range(4)))
    assert L.num(kinetic_matrix[1,2])==beta
    # Ordered cubic Majorana tensor, including both gaugino assignments:
    # swapping odd legs and interchanging the antisymmetric colors
    # each supply one minus.
    tensor=M.gaugino_gluon().terms[0].tensor
    tree_euler=L.num((tensor[1,:,2]+tensor[2,:,1])@p1)*f(3,1,2)
    assert tree_euler==-S.I*E
    return Q,sum(tree_V.values()),sum(tree_D.values()),int(q@q),tree_euler

def read_bulk(path):
    data=defaultdict(dict)
    for line in path.read_text().splitlines():
        m=re.fullmatch(r"(-?\d+) (Euler|rigid) (\S+) \d+ (\S+) (\S+) (\S+) (\S+) explicit_hat (\S+)",line)
        assert m,line
        k,sector,family,p,a,b,c,h=m.groups()
        assert family not in data[int(k),sector]
        data[int(k),sector][family]=(S.sympify(p),complex(a),complex(b),complex(c),S.sympify(h))
    return data

def run(bulk,source):
    tab=read_bulk(bulk)
    stitched=[]
    for s in (-1,0,1,2):
        Q,V,D,sq,tree_euler=tree(s)
        # Convert Euler's ordered Lambda-minus coefficient to its
        # variation by differentiating in the first Grassmann slot.
        # For the ordered vector antifield the opposite sign was
        # tested directly against the rigid variation of the tree action.
        e={j:sum(v[j] for v in tab[s,"Euler"].values()) for j in range(5)}
        r={j:sum(v[j] for v in tab[s,"rigid"].values()) for j in range(5)}
        left=Q/tree_euler
        right=-S.I*Q
        pole=left*e[0]+right*r[0]+3*(V+D)
        assert S.simplify(pole+6*(1+s))==0,(s,pole)
        vals=[]
        for j,mu in ((1,1),(2,2),(3,1)):
            ln=math.log(mu/sq)
            # Both ordinary 2-point residues are +3 times their tree
            # tensors on this SU(3) color line. The finite constants
            # differ and are not used to constrain the contrast.
            ans=complex(left)*(e[j]+complex(e[4]))+complex(right)*(r[j]+complex(r[4]))
            ans+=3*(complex(V)*(2+ln)+complex(D)*(1+ln))
            vals.append(ans)
        assert abs(vals[1]-vals[0]-complex(pole)*math.log(2))<1e-7
        assert abs(vals[2]-vals[0])<1e-6
        print(s,"tree V, D, Euler",V,D,Q,"bulk pole",pole,"finite",vals)
        stitched.append(vals)
    def d3(xs):
        a,b,c,d=xs
        return d-3*c+3*b-a
    contrasts=list(map(d3,zip(*stitched)))
    print("sewn bulk contrasts",*contrasts)
    src={}
    for line in source.read_text().splitlines():
        if line.startswith("signed total ordinary source contrast "):
            unused,j,value=line.rsplit(" ",2)
            src[int(j)]=complex(value)
    assert set(src)=={0,1,2}
    residual=[src[j]+v for j,v in enumerate(contrasts)]
    assert abs(residual[0]-residual[1])<1e-7 and abs(residual[0]-residual[2])<1e-6
    assert abs(residual[0])>0.4
    print("residuals (diagnostic, not a completed Ward identity):",*residual)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("bulk",type=Path)
    p.add_argument("source",type=Path)
    args=p.parse_args()
    run(args.bulk,args.source)
