#!/usr/bin/env python3
"""Check fixed-loop bulk partners and upper-only triangle support."""
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import numpy as np
import sympy as S

H=Path(__file__).resolve().parent
B=SourceFileLoader("bulk_minus",str(H/"check-bb-g3-ordinary-minus-antifield-bulk.py")).load_module()
U=B.U
I=S.I
T=S.Symbol("triangle_2_5_7")
p0,q0,r0=((1,0,2,0),(0,1,0,1),(2,-1,1,2))

def f(r,V):
    a=lambda x:x[0]+I*x[3]
    b=lambda x:x[1]-I*x[2]
    return b(r)*a(V)-a(r)*b(V)

def expected(j):
    return -(1+j*I)*T+S.Rational(3,2)*(S.log(7)-S.log(5))+3*j*I*(S.log(2)-S.log(7))/5

def audit():
    count=0
    mat=S.zeros(2,4)
    for geo in range(2):
        receipt=json.loads((H/"out"/f"bb-g3-ordinary-minus-antifield-polarization-basis-geometry{geo}.json").read_text())
        assert len(receipt["rows"])==8
        for row in receipt["rows"]:
            p,q,r=map(S.Matrix,row["momenta"])
            v=S.eye(4)[:,row["vector_unit_component"]]
            j=row["gluino_spin"]-1
            groups={n:tuple(map(S.sympify,vals)) for n,vals in row["full_groups"].items()}
            def abs2(s):
                return s.dot(s)
            assert abs2(r)>0
            scales=[(abs2(q),abs2(r),abs2(q+r)),(abs2(p+q),abs2(r),abs2(p+q+r))]
            tags=[S.Symbol("triangle_"+"_".join(map(str,sorted(s)))) for s in scales]
            assert tags[0]!=tags[1]
            for t in tags:
                assert all(x[1].coeff(t)==0 for n,x in groups.items() if not n.startswith("upper/"))
                assert S.expand(sum(x[1].coeff(t) for n,x in groups.items() if n.startswith("upper/")))==0
                count+=1
            l=np.eye(4,dtype=int)[j+1]
            vv=np.array(v,dtype=int).reshape(4)
            # Use the pinned cubic tree source at two geometries. Its
            # selected curvature term is [V,V], hence no derivative.
            terms=[x for x in U.s_minus("D").terms if len(x.slots)==3 and x.order==1]
            assert terms and all(not x.mom_slots for x in terms)
            s0v=U.M.QV_bar_spinor()@l
            tree=B.B.tree_insert(U.s_minus("D"),np.array(row["momenta"]),(s0v,1,vv),("V","D","V"))
            L=S.Symbol("log_mu2")
            assert tuple(map(S.expand,groups["bulk/quadratic_rigid"]))==(
                2*tree,S.expand(2*tree*(2+L-S.log(abs2(p)))),0)
            mat[j-1,row["vector_unit_component"]]=2*tree
            if geo==0:
                entries=[x for name,x in groups.items() if name.startswith("bulk/vector_spectator_")]
                assert len(entries)==4
                bulk=[S.expand(sum(x[i] for x in entries)) for i in range(3)]
                assert bulk[0]==bulk[2]==0
                assert S.expand(bulk[1]-f(r,v)*expected(j))==0
    assert mat==S.Matrix([[0,4*I,4,0],[-4,0,0,-4*I]])
    # Direct loop replay with a new vector momentum and non-Cartesian
    # polarization. Only p,q enter the loop; verify the actual tree
    # spectator normalization, not just the dependence on z.
    j=2
    ray=np.array((-1,-1,1,2))
    pol=np.array((1,2,-1,1))
    result=B.other_spectator(np.array(p0),np.array(q0),ray,np.eye(4,dtype=int)[j+1],pol)
    vals=[S.expand(sum(r[i] for r in result.values())) for i in range(3)]
    assert vals[0]==vals[2]==0 and S.expand(vals[1]-f(ray,pol)*expected(j))==0
    return {"upper_only_triangle_zero_coefficients_fixed_checks":count,
            "quadratic_bulk_pole_polarization_matrix":list(map(str,mat)),
            "vector_spectator_fresh_r":list(map(int,ray)),
            "vector_spectator_fresh_polarization":list(map(int,pol)),
            "vector_spectator_fresh_direct_pole_barred_hat":list(map(str,vals)),
            "vector_spectator_formula_normalized":[str(expected(j)) for j in (1,2)]}

if __name__=="__main__":
    outcome=audit()
    print(json.dumps(outcome,indent=2))
    (H/"out/bb-g3-variable-shape-fixed-bulk.json").write_text(json.dumps(outcome,indent=2)+"\n")
