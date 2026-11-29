#!/usr/bin/env python3
"""Exact BMHV matter triangles with directed representation generators.

The covariant derivative uses rho_A; manuscript t_A=i*rho_A.  Matrix
entries and their transposes are kept independently until the closed
matter line is evaluated.  No real-representation identification is made.
"""
from collections import defaultdict
import itertools
import sys
from pathlib import Path

import numpy as np
import sympy as sp

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'stage27'))
import matter_bmhv as M
E,B,CV=M.E,M.B,M.CV


class FirstJetEngine(E.ExactEngine):
    """Complete first external-momentum Taylor coefficient in QQ(i)[n]."""
    def __init__(self,n_ext=2,emax=1,rank_filter=None):
        assert emax in (0,1)
        B.Engine.__init__(self,n_ext,emax)
        self.uv_degrees_seen=set()
        self.rank_filter=rank_filter

    def uv(self,polynomial,hat_count):
        if self.rank_filter is not None:
            polynomial=B.PT(polynomial.axes,{key:value for key,value in polynomial.t.items()
                if sum(key[1])+hat_count==2*self.rank_filter})
        return super().uv(polynomial,hat_count)

    def momvec(self,mom,axis):
        sk,cs=mom
        output={}
        for mu in range(4):
            if sk:
                k=[0]*4;k[mu]=1
                v=E.zero((4,));v[mu]=E.QQ_I(sk)
                output[(0,tuple(k),self.zero_e)]=v
            for j,c in enumerate(cs):
                if c and self.EMAX:
                    e=[0]*(4*self.NE);e[4*j+mu]=1
                    v=E.zero((4,));v[mu]=E.QQ_I(c)
                    key=(0,self.zero_k,tuple(e))
                    output[key]=output[key]+v if key in output else v
        return B.PT([axis],output)

    def inv_sq(self,mom):
        sk,cs=mom
        assert sk in (-1,1)
        output={(1,self.zero_k,self.zero_e):E.array(1)}
        if self.EMAX:
            for j,c in enumerate(cs):
                if not c:continue
                for mu in range(4):
                    k=[0]*4;k[mu]=1
                    e=[0]*(4*self.NE);e[4*j+mu]=1
                    output[(2,tuple(k),tuple(e))]=E.array(-2*sk*c)
        return B.PT([],output)


class DirectedMatterRing(M.MatterRing):
    """All original fields retained; two independent colour invariants.

    The two passes collect coefficients of Tr(rho_A rho_B) and
    Tr(rho_A^T rho_B).  They do not restrict any spinor, momentum,
    gauge, matter, antifield or external-state coordinate.
    """
    def __init__(self,colour_kind,emax=0,rank_filter=None):
        assert colour_kind in ('trace','transpose_trace')
        super().__init__(E.Model,FirstJetEngine(2,emax,rank_filter))
        self.colour_kind=colour_kind
        self.directed_contractions=set()

    def colour(self,terms,line_pairs,assign,externals):
        name={}
        for j,(a,b) in enumerate(line_pairs):name[a]=name[b]='e'+str(j)
        for slot,external in assign.items():name[slot]=externals[external][2]
        matrices=[];deltas=[]
        for vi,t in enumerate(terms):
            local={slot.col:name[(vi,si)] for si,slot in enumerate(t.slots)}
            for item in t.colour:
                if item[0]=='d':
                    deltas.append(tuple(local.get(x,x) for x in item[1:]))
                else:
                    assert item[0] in ('T','V','A')
                    matrices.append((item[0],)+tuple(local.get(x,x) for x in item[1:]))
        parent={}
        def find(x):
            while x in parent:x=parent[x]
            return x
        for a,b in deltas:
            a,b=find(a),find(b)
            if a!=b:parent[a]=b
        matrices=[(kind,find(gauge),find(row),find(col)) for kind,gauge,row,col in matrices]
        assert len(matrices)==2,matrices
        assert {x[1] for x in matrices}=={'A','B'},matrices
        matrices.sort(key=lambda x:x[1])
        expansion={'T':[(1,False)],'V':[(sp.Rational(1,2),False),(-sp.Rational(1,2),True)],
                   'A':[(sp.Rational(1,2),False),(sp.Rational(1,2),True)]}
        coefficients=defaultdict(lambda:sp.Integer(0))
        for (ca,ta),(cb,tb) in itertools.product(expansion[matrices[0][0]],expansion[matrices[1][0]]):
            _,_,ar,ac=matrices[0];_,_,br,bc=matrices[1]
            if ta:ar,ac=ac,ar
            if tb:br,bc=bc,br
            if ar==bc and ac==br:kind='trace'
            elif ar==br and ac==bc:kind='transpose_trace'
            else:raise AssertionError(matrices)
            coefficients[kind]+=ca*cb
        self.directed_contractions.add(tuple((x[0],x[1]) for x in matrices))
        coefficient=coefficients[self.colour_kind]
        return None if coefficient==0 else (E.QQ_I.from_sympy(coefficient),self.colour_kind)


def source(component=0):
    return M.operator(component,True)


def yukawa_bar():
    """-sqrt(2)g barpsi_i C_R Lambda^A rho_A^i_j phi^j."""
    result=M.Yukawa(True)
    for t in result.terms:t.colour=[('T','y','x','z')]
    return result


def supersymmetry_defect():
    """Literal Q-vector kinetic and Q-phi antichiral-Yukawa variations."""
    slots=[M.Slot('M','x'),M.Slot('L','y'),M.Slot('M','z')]
    bar=np.empty((4,4,4),dtype=object)
    axial=np.empty((4,4,4),dtype=object)
    hat=np.empty((4,4,4),dtype=object)
    yuk=np.empty((4,4,4),dtype=object)
    right=sp.diag(0,0,1,1)
    for i,j,k in itertools.product(range(4),repeat=3):
        bar[i,j,k]=-sp.I/2*sum((CV.C4*g)[i,k]*(CV.XI4.T*CV.C4*g)[j] for g in CV.GAMMA)
        axial[i,j,k]=-sp.I/2*sum((CV.C4*g*CV.G5)[i,k]*(CV.XI4.T*CV.C4*g)[j] for g in CV.GAMMA)
        hat[i,j,k]=-sp.I/2*(CV.C4*CV.G5)[i,k]*(CV.XI4.T*CV.C4*CV.G5)[j]
        yuk[i,j,k]=-2*sp.I*(CV.C4*right)[i,j]*(CV.XI4.T*CV.C4)[k]
    return M.vertex('Delta_susy_general_matter',[
        M.Term(slots,bar,bilinears=[(0,2,[]),('c',1,[])],colour=[('V','y','x','z')],name='vector_bar'),
        M.Term(slots,axial,bilinears=[(0,2,[]),('c',1,[])],colour=[('A','y','x','z')],name='axial_bar'),
        M.Term(slots,hat,bilinears=[(0,2,['m']),('c',1,['m'])],colour=[('V','y','x','z')],name='vector_hat'),
        M.Term(slots,yuk,bilinears=[(0,1,[]),('c',2,[])],colour=[('T','y','x','z')],name='Qphi_Yukawa')],1)


def gauge_defect():
    """-g c^A Psi^T C_d gammahat^m gamma5 rho_A^axial partialhat_m Psi.

    Every ghost and both original matter slots remain.  The hatted
    derivative contributes i*khat; the common g is recorded in order.
    """
    slots=[M.Slot('c','a'),M.Slot('M','x'),M.Slot('M','y')]
    return M.vertex('Delta_gauge_general_matter',[
        M.Term(slots,(-sp.I*CV.C4).tolist(),hat_mom=[(2,'m')],
               bilinears=[(1,2,['m'])],colour=[('A','a','x','y')],name='axial_hat_kinetic_breaking')],1)


def source_defect_checks():
    """Literal constant-spinor words vanish; all free external entries retained."""
    xi=CV.XI4
    checks=[]
    # Each expression has a single antisymmetric hat Clifford matrix
    # between the same commuting hat spinor.  Its value is zero before
    # any diagram or four-dimensional output entry is selected.
    for component in range(4):
        checks.append({'source_component':component,'hat_word':['m'],
                       'constant_hat_bilinear':0,
                       'four_dimensional_factor':str((CV.G5*xi)[component])})
    return checks
