#!/usr/bin/env python3
"""Exact original f, E_f and three-gluon vertices for one-loop order g^3.

The vertices are literal exact reconstructions of stage25/model.py from the
manuscript matrices; no heat-kernel coefficients are read. Each explicit power
of g is carried by Term.order or Vertex.order, exactly as in the original
engine. Use sources(dot) for O=f^A*barlambda_dot^B and E_O.
"""
from itertools import product
from pathlib import Path
import json
import numpy as np
import sympy as s

import dr_g3_engine as E
B,CV=E.B,E.CV


def sympy_tensor(values):
    raw=np.asarray(values,dtype=object)
    out=np.empty(raw.shape,dtype=object)
    for idx in np.ndindex(raw.shape):
        value=raw[idx]
        out[idx]=E.QQ_I.to_sympy(value) if isinstance(value,E.QQ_I.dtype) else s.sympify(value)
    return out


def exact_product(first,second,name):
    """Product with original slot order, hat chains, colour and coupling degree."""
    out=[]
    for a,b in product(first,second):
        n1=len(a.slots)
        slots=[]
        for prefix,t in [('1',a),('2',b)]:
            slots += [B.Slot(x.f,prefix+x.col,x.hat,None if x.label is None else prefix+x.label) for x in t.slots]
        na=sum(x.axis() for x in a.slots);nb=sum(x.axis() for x in b.slots)
        ma=len(a.mom_slots);mb=len(b.mom_slots)
        tensor=np.multiply.outer(a.tensor,b.tensor)
        perm=list(range(na))+list(range(na+ma,na+ma+nb))+list(range(na,na+ma))+list(range(na+ma+nb,na+ma+nb+mb))
        tensor=np.transpose(tensor,perm)
        momenta=list(a.mom_slots)+[n1+j for j in b.mom_slots]
        hats=[(j,'1'+label) for j,label in a.hat_mom]+[(n1+j,'2'+label) for j,label in b.hat_mom]
        bilinears=[(x,y,['1'+w for w in word]) for x,y,word in a.bilinears]
        bilinears += [(x if x=='c' else n1+x,y if y=='c' else n1+y,['2'+w for w in word]) for x,y,word in b.bilinears]
        def recolour(c,prefix,names):
            if c[0]=='d':return ('d',)+tuple(prefix+x if x in names else x for x in c[1:])
            return tuple(prefix+x if x in names else x for x in c)
        colour=[recolour(c,'1',{x.col for x in a.slots}) for c in a.colour]+[recolour(c,'2',{x.col for x in b.slots}) for c in b.colour]
        out.append(E.term(slots,sympy_tensor(tensor),mom_slots=momenta,hat_mom=hats,
                          bilinears=bilinears,colour=colour,name=a.name+'*'+b.name,order=a.order+b.order))
    return B.Vertex(name,out,0)


def kappa_sigma():
    p=s.symbols('p0:4');lam=s.symbols('Lambda0:4')
    Cg=[CV.C4*g for g in CV.GAMMA]
    QV=[s.I*sum(CV.XI4[i]*Cg[mu][i,j]*lam[j] for i,j in product(range(4),repeat=2)) for mu in range(4)]
    derivatives=[sum(CV.SIG[mu][0,da]*s.I*p[mu] for mu in range(4)) for da in range(2)]
    QVplus=[sum(CV.SIG[mu][0,da]*QV[mu] for mu in range(4)) for da in range(2)]
    Qf=s.expand(s.I*(derivatives[0]*QVplus[1]-derivatives[1]*QVplus[0])/2)
    eom=s.expand(sum(Cg[mu][CV.L_MINUS,j]*s.I*p[mu]*lam[j] for mu,j in product(range(4),repeat=2)))
    kappa=s.cancel(-Qf/eom)
    assert kappa==1 and s.expand(Qf+kappa*eom)==0
    return kappa


KAPPA=kappa_sigma()


def f_part(col='A'):
    linear=s.MutableDenseNDimArray.zeros(4,4)
    nonlinear=s.MutableDenseNDimArray.zeros(4,4)
    for nu,rho in product(range(4),repeat=2):
        linear[nu,rho]=-s.Rational(1,2)*(CV.SIG[rho][0,0]*CV.SIG[nu][0,1]-CV.SIG[rho][0,1]*CV.SIG[nu][0,0])
        nonlinear[nu,rho]=s.I*s.Rational(1,2)*CV.SIG[nu][0,0]*CV.SIG[rho][0,1]
    return [E.term([B.Slot('V','x')],linear.tolist(),mom_slots=[0],colour=[('d','x',col)],name='f_lin'),
            E.term([B.Slot('V','y'),B.Slot('V','z')],nonlinear.tolist(),colour=[(col,'y','z')],name='f_nl',order=1)]


def E_f(col='A'):
    row=list((CV.C4*CV.G5)[CV.L_MINUS,:])
    return [E.term([B.Slot('L','x')],[KAPPA*s.I*v for v in row],hat_mom=[(0,'m')],
                   bilinears=[('c',0,['m'])],colour=[('d','x',col)],name='Ef_lin'),
            E.term([B.Slot('V','y',True,'m'),B.Slot('L','z')],[KAPPA*v for v in row],
                   bilinears=[('c',1,['m'])],colour=[(col,'y','z')],name='Ef_nl',order=1)]


def spinor_component(component,col='B'):
    assert component in range(4)
    tensor=[s.Integer(int(i==component)) for i in range(4)]
    return [E.term([B.Slot('L','x')],tensor,bilinears=[('c',0,[])],colour=[('d','x',col)],name=f'L{component}')]


def three_gluon():
    # -g F_abc (partial_M V_N^a) V_M^b V_N^c, partial -> i p(slot0).
    bar=s.MutableDenseNDimArray.zeros(4,4,4,4)
    for a,b,c,m in product(range(4),repeat=4):
        bar[a,b,c,m]=-s.I*int(a==c)*int(b==m)
    identity=s.eye(4)*(-s.I)
    return B.Vertex('3g',[
        E.term([B.Slot('V','x'),B.Slot('V','y'),B.Slot('V','z')],bar.tolist(),mom_slots=[0],
               colour=[('x','y','z')],name='3g_bbb'),
        E.term([B.Slot('V','x',True,'n'),B.Slot('V','y'),B.Slot('V','z',True,'n')],identity.tolist(),mom_slots=[0],
               colour=[('x','y','z')],name='3g_hbh'),
        E.term([B.Slot('V','x'),B.Slot('V','y',True,'m'),B.Slot('V','z')],identity.tolist(),hat_mom=[(0,'m')],
               colour=[('x','y','z')],name='3g_bhb'),
        E.term([B.Slot('V','x',True,'n'),B.Slot('V','y',True,'m'),B.Slot('V','z',True,'n')],-s.I,hat_mom=[(0,'m')],
               colour=[('x','y','z')],name='3g_hhh')],1)


def sources(dot):
    assert dot in (0,1)
    spinor=spinor_component(2+dot,'B')
    return {'O':exact_product(f_part('A'),spinor,'fbarlambda'),
            'E':exact_product(E_f('A'),spinor,'E_fbarlambda'),
            'odd':True,
            'Delta0_insertion_order_sign':-1}


def sequences(part):
    """Exhaustive cubic order lists; impossible field species die in Ring.run.

    Quartic gauge interactions have >=2 external V slots and cannot occur in
    the specified LLV channel (the sources have no external anti/ghosts).
    """
    gg,delta=E.exact_vertices();g3=three_gluon()
    ordinary=(gg,g3)
    out=[]
    if part=='E':
        # Source term orders are 0 (linear) or1 (nonlinear); total target is3.
        for length in (2,3):
            out += [list(seq) for seq in product(ordinary,repeat=length)]
    elif part=='Delta0':
        for length in (1,2):
            for seq in product(ordinary,repeat=length):
                for pos in range(length+1):
                    out.append(list(seq[:pos])+[delta]+list(seq[pos:]))
    else:raise ValueError(part)
    return out


def main():
    import model as legacy
    checks={}
    def exact_legacy(t):
        # Validation only: finite dyadic inputs in the existing literal action.
        out=np.empty(t.shape,dtype=object)
        for idx in np.ndindex(t.shape):
            z=complex(t[idx]);out[idx]=s.Rational(str(z.real))+s.I*s.Rational(str(z.imag))
        return out
    def compare(name,new,old):
        checks[name+'_terms']=len(new)==len(old)
        for j,(a,b) in enumerate(zip(new,old)):
            aa=sympy_tensor(a.tensor);bb=exact_legacy(b.tensor)
            checks[f'{name}_{j}_tensor']=aa.shape==bb.shape and all(s.expand(x-y)==0 for x,y in zip(aa.flat,bb.flat))
            checks[f'{name}_{j}_metadata']=(
                [(x.f,x.col,x.hat,x.label) for x in a.slots]==[(x.f,x.col,x.hat,x.label) for x in b.slots]
                and a.mom_slots==b.mom_slots and a.hat_mom==b.hat_mom and a.bilinears==b.bilinears
                and a.colour==b.colour and a.order==b.order)
    compare('f',f_part(),legacy.f_part('A'))
    compare('Ef',E_f(),legacy.E_f('A'))
    compare('3g',three_gluon().terms,legacy.three_gluon().terms)
    for dot in (0,1):
        compare(f'O_{dot}',sources(dot)['O'].terms,legacy.product(legacy.f_part('A'),legacy.spinor_component(2+dot,'B'),'O').terms)
        compare(f'E_{dot}',sources(dot)['E'].terms,legacy.product(legacy.E_f('A'),legacy.spinor_component(2+dot,'B'),'E').terms)
    checks['exact_kappa_from_free_action']=KAPPA==1
    checks['odd_operator_Delta_sign']=all(sources(dot)['Delta0_insertion_order_sign']==-1 for dot in (0,1))
    assert all(checks.values()),checks
    report={'coefficient_field':'QQ(i)','fitted_coefficients':False,
            'normalization':'literal stage25 model, exact reconstruction from original sigma/Clifford matrices',
            'free_action_kappa_sigma':str(KAPPA),'check_count':len(checks),'all_pass':all(checks.values()),'checks':checks,
            'sequences_E':[[v.name for v in seq] for seq in sequences('E')],
            'sequences_Delta0':[[v.name for v in seq] for seq in sequences('Delta0')],
            'Delta0_sign_for_odd_source':-1,
            'finite_bulk_prescription':'b=0, a=-(b-a)_required; no gaugino kinetic finite restoring term',
            'scope':'vertices and sequence preparation only; full channel requires its exact ring evaluation'}
    Path(__file__).with_suffix('.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({'check_count':len(checks),'all_pass':all(checks.values()),'E_sequences':len(sequences('E')),'Delta0_sequences':len(sequences('Delta0'))},indent=2))


if __name__=='__main__':main()
