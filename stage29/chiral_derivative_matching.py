#!/usr/bin/env python3
"""Ordinary source/partner poles for one differentiated chiral bilinear.

Includes both original matter gauge triangles, the explicit covariant-
connection source bubble, and the Q(connection) partner bubble.
"""
from __future__ import annotations
import argparse
import itertools
import json
from pathlib import Path
import sys

import sympy as sp

import chiral_derivative as K
C,F,D=K.C,K.F,K.D
M=C.M


class ClosedRing(K.OpenMatterFPRing):
    colour=C.DirectedMatterRing.colour
    def __init__(self,colour_kind):
        super().__init__(('AB',False,False))
        self.colour_kind=colour_kind
        self.directed_contractions=set()


def fermion_gauge():
    slots=[M.Slot('M','x'),M.Slot('V','y'),M.Slot('M','z')]
    barred=[[[ (F.CV.C4*F.CV.GAMMA[mu])[i,j]/2 for j in range(4)] for mu in range(4)] for i in range(4)]
    axial=[[[ (F.CV.C4*F.CV.GAMMA[mu]*F.CV.G5)[i,j]/2 for j in range(4)] for mu in range(4)] for i in range(4)]
    return M.vertex('original_matter_gauge',[
        M.Term(slots,barred,bilinears=[(0,2,[])],colour=[('V','y','x','z')],name='barred_vector'),
        M.Term(slots,axial,bilinears=[(0,2,[])],colour=[('A','y','x','z')],name='barred_axial'),
        M.Term([M.Slot('M','x'),M.Slot('V','y',True,'m'),M.Slot('M','z')],
            (F.CV.C4*F.CV.G5/2).tolist(),bilinears=[(0,2,['m'])],colour=[('V','y','x','z')],name='hatted_vector')],1)


def scalar_gauge():
    slots=[M.Slot('Pb','x'),M.Slot('V','y'),M.Slot('P','z')]
    hats=[M.Slot('Pb','x'),M.Slot('V','y',True,'m'),M.Slot('P','z')]
    return M.vertex('original_scalar_gauge',[
        M.Term(slots,(-sp.I*sp.eye(4)).tolist(),mom_slots=[0],colour=[('T','y','x','z')],name='bar_dbarphi'),
        M.Term(slots,(sp.I*sp.eye(4)).tolist(),mom_slots=[2],colour=[('T','y','x','z')],name='bar_dphi'),
        M.Term(hats,-sp.I,hat_mom=[(0,'m')],colour=[('T','y','x','z')],name='hat_dbarphi'),
        M.Term(hats,sp.I,hat_mom=[(2,'m')],colour=[('T','y','x','z')],name='hat_dphi')],1)


def plain_source():
    source=C.source(0)
    source.terms[0].letter=['X','Y']
    source.terms[0].weight=['1','1']
    source.terms[0].genE=False
    return source


def connection_source(dot,partner=False):
    # D barphi = partial barphi - g barphi rho_A V_A.
    # QV_+dot = -2 barlambda_dot; source order remains Pb,L,M.
    slots=[M.Slot('Pb','x'),M.Slot('L' if partner else 'V','y'),M.Slot('M','z')]
    tensor=[[2*int(mu==2+dot)*int(j==0) if partner else -F.CV.SIG[mu][0,dot]*int(j==0)
             for j in range(4)] for mu in range(4)]
    term=M.Term(slots,tensor,bilinears=([('c',1,[]),('c',2,[])] if partner else [('c',2,[])]),
        colour=[('T','y','x','z')],name='Qconnection' if partner else 'connection',order=1)
    term.letter=[None,None,None]
    term.weight=['1','1','1']
    term.genE=False
    return M.vertex(term.name,[term],0)


def collect(source,sequences,externals,left_word=()):
    total={}
    census=[]
    for colour_kind in ('trace','transpose_trace'):
        ring=ClosedRing(colour_kind)
        for sequence in sequences:
            result=ring.run(source,sequence,externals,order=2)
            for key,polynomial in result.items():
                for powers,dimensions in polynomial.items():
                    out=total.setdefault(key,{}).setdefault(powers,{})
                    for n,tensor in dimensions.items():
                        out[n]=out[n]+tensor if n in out else tensor
            census.append({'colour':colour_kind,'vertices':[v.name for v in sequence],
                'angular_ranks':sorted(ring.E.angular_ranks),'delta_powers':sorted(ring.E.delta_powers)})
    data={'results':{'ordinary':total},'mons':ring.mons}
    return {'pole':D.evaluate_words(data,left_word,(),0),
            'evanescent_dimension_tail':D.evaluate_words(data,left_word,(),1),
            'census':census}


def calculate(dot):
    yukawa=C.yukawa_bar()
    source=plain_source()
    externals=[('V',0,'A'),('L',1,'B')]
    triangles={}
    for name,vertex in [('fermion',fermion_gauge()),('scalar',scalar_gauge())]:
        triangles[name]=collect(source,[[vertex,yukawa],[yukawa,vertex]],externals,(dot,))
    connection=collect(connection_source(dot),[[yukawa]],externals)
    partner=collect(connection_source(dot,True),[[yukawa]],[('L',0,'A'),('L',1,'B')])
    return {'triangles':triangles,'connection':connection,'partner':partner}


def add(*values):
    result={}
    for value in values:
        for key,coefficient in value.items():
            result[key]=result.get(key,0)+coefficient
    return {key:sp.expand(value) for key,value in result.items() if sp.expand(value)!=0}


def vector_variation(source):
    """Q on the vector leg plus the actual external-fermion interchange."""
    p=sp.symbols('p0:8')
    exchange={p[j]:p[(j+4)%8] for j in range(8)}
    output={}
    for colour in ('trace','transpose_trace'):
        for a,b in itertools.product(range(4),repeat=2):
            value=0
            for mu in range(4):
                value+=(F.CV.XIV.T*F.CV.C4*F.CV.GAMMA[mu])[a]*source.get((colour,(mu,b)),0)
                reverse=sp.sympify(source.get((colour,(mu,a)),0)).subs(exchange,simultaneous=True)
                value-=(F.CV.XIV.T*F.CV.C4*F.CV.GAMMA[mu])[b]*reverse
            value=sp.expand(value)
            if value!=0:
                output[colour,(a,b)]=value
    return output


def serial(values):
    return [{'colour':key[0],'indices':key[1],'value':str(value)} for key,value in sorted(values.items())]


def certificate():
    checks={}
    records=[]
    def check(name,value):
        checks[name]=bool(value)
        assert value,name
    p=sp.symbols('p0:8')
    field_strength=[-sp.Rational(1,2)*sum(
        (F.CV.SIG[r][0,0]*F.CV.SIG[mu][0,1]-F.CV.SIG[r][0,1]*F.CV.SIG[mu][0,0])*p[r]
        for r in range(4)) for mu in range(4)]
    qslash=sum((p[4+mu]*F.CV.GAMMA[mu] for mu in range(4)),sp.zeros(4))
    # This is the independent complete original no-derivative matter
    # bubble, integrated without expanding the scalar massless bubble.
    # Its full result is i/2 * gamma.q times that scalar bubble.
    original_bubble=[sp.I*qslash[0,b]/2 if b>=2 else 0 for b in range(4)]
    for dot in range(2):
        data=calculate(dot)
        total=add(data['triangles']['fermion']['pole'],data['triangles']['scalar']['pole'],data['connection']['pole'])
        varied=vector_variation(total)
        check('complete_source_partner_pole_'+str(dot),add(varied,{key:-v for key,v in data['partner']['pole'].items()})=={})
        check('connection_partner_pole_'+str(dot),add(vector_variation(data['connection']['pole']),{key:-v for key,v in data['partner']['pole'].items()})=={})
        check('connection_no_evanescent_tail_'+str(dot),not data['connection']['evanescent_dimension_tail'])
        check('partner_no_evanescent_tail_'+str(dot),not data['partner']['evanescent_dimension_tail'])
        for colour in ('trace','transpose_trace'):
            for mu,b in itertools.product(range(4),repeat=2):
                expected=-field_strength[mu]*int(b==2+dot) if colour=='trace' else 0
                check('full_field_strength_source_pole_'+str((dot,colour,mu,b)),sp.expand(total.get((colour,(mu,b)),0)-expected)==0)
                expected=-F.CV.SIG[mu][0,dot]*original_bubble[b] if colour=='trace' else 0
                check('original_connection_bubble_'+str((dot,colour,mu,b)),
                    sp.expand(data['connection']['pole'].get((colour,(mu,b)),0)-expected)==0)
        no_connection=add(data['triangles']['fermion']['pole'],data['triangles']['scalar']['pole'])
        check('omitting_connection_fails_partner_identity_'+str(dot),
            bool(add(vector_variation(no_connection),{key:-v for key,v in data['partner']['pole'].items()})))
        # The finite hatted residue in the ordinary fermion triangle must
        # survive. It equals minus the transpose part of the calculated
        # finite gauge-restoring source with its first-derivative moment.
        plus_momentum=sum(F.CV.SIG[mu][0,dot]*(p[mu]+2*p[4+mu]) for mu in range(4))
        for colour in ('trace','transpose_trace'):
            for mu,b in itertools.product(range(4),repeat=2):
                restoring=0
                if colour=='transpose_trace' and b>=2:
                    restoring=-sp.Rational(1,6)*plus_momentum*sum(F.CV.SIG[mu][0,a]*F.CV.EPS_UP[a,b-2] for a in range(2))
                actual=data['triangles']['fermion']['evanescent_dimension_tail'].get((colour,(mu,b)),0)
                check('nonzero_hatted_finite_residue_'+str((dot,colour,mu,b)),sp.expand(actual+restoring)==0)
        check('hatted_residue_not_discardable_'+str(dot),bool(data['triangles']['fermion']['evanescent_dimension_tail']))
        record={'source_dotted_index':dot,'total_source_pole':serial(total),'varied_source_pole':serial(varied),
            'partner_pole':serial(data['partner']['pole']),
            'families':{name:{'pole':serial(value['pole']),'evanescent_dimension_tail':serial(value['evanescent_dimension_tail']),'census':value['census']}
                for name,value in dict(data['triangles'],connection=data['connection'],partner=data['partner']).items()}}
        records.append(record)
    return {'title':'Original ordinary source and Q(connection) partner for one derivative on the antiscalar',
        'units':'sqrt(2)*g^2/(16*pi^2); pole coefficients multiply 1/epsilon',
        'loop_measure':'((exp(EulerGamma)*mu^2)/(4*pi))^epsilon * d^(4-2*epsilon)k/(2*pi)^(4-2*epsilon)',
        'complete_scalar_massless_bubble':'exp(EulerGamma*epsilon)*(mu^2)^epsilon/(16*pi^2) * gamma(epsilon)*gamma(1-epsilon)^2/gamma(2-2*epsilon) * (q^2)^(-epsilon)',
        'results':records,'check_count':len(checks),'all_checks_pass':all(checks.values()),'checks':checks}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check',action='store_true')
    args=parser.parse_args()
    data=certificate()
    path=Path(__file__).with_suffix('.json')
    content=json.dumps(data,indent=2)+'\n'
    if args.check:
        assert path.read_text()==content
    else:
        path.write_text(content)
    print(json.dumps({'check_count':data['check_count'],'all_checks_pass':data['all_checks_pass']}))


if __name__=='__main__':
    main()
