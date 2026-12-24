#!/usr/bin/env python3
"""Check the nonlinear-source logarithm against the legacy linear-source Ward lock."""
import json
import sympy as sp
import ol_engine as E
from step13_operator import OpModes
from analysis_ops import parse_poly

def run():
    records=json.loads((E.OUT/'analysis_ops.json').read_text())
    row=next(v for v in records if v['theory']=='pure' and v['pair']==['b','','b',''])
    old={'A_P':row['A_P'],'old_MA':row['M(A_O)'],
         'raw_rat':row['s_1 O raw rational'],'raw_log':row['s_1 O raw log(3/2)']}
    new=json.loads((E.OUT/'covariant_bb_g2_bubble.json').read_text())
    md=OpModes()
    S=md.S
    M=E.free_derivation(md,['p1','p2'])
    Pi=E.project_all(md,['p1','p2'])
    H=E.homotopy_K(md,['p1','p2'])
    ap=parse_poly(md,old['A_P'])
    ma=parse_poly(md,new['free_variation_source_log'])
    total=S.add(ap,ma)
    print('AP',len(ap),'M A(completion)',len(ma),'sum',len(total),flush=True)
    old_m=parse_poly(md,old['old_MA'])
    assert old_m==ap
    assert not total and len(ap)==len(ma)==30
    records={}
    for k in ('rat','log2','log3_2'):
        d=parse_poly(md,new['cut_finite'],part=k)
        if k=='rat':
            d=S.add(d,parse_poly(md,old['raw_rat']))
        elif k=='log3_2':
            d=S.add(d,parse_poly(md,old['raw_log']))
        proj=Pi(d)
        primitive=H(d)
        assert not M(d)
        assert S.add(M(primitive),proj)==d
        if k!='rat':
            assert not proj
        if k=='log2':
            assert not d
        records[k]={'row':E.show(md,d),'free_class':E.show(md,proj),'free_primitive':E.show(md,primitive)}
        print(k,len(d),'M',len(M(d)),'Pi',len(proj),'homotopy identity True',flush=True)
    print('Power',len(new['cut_power']))
    assert not new['cut_power']
    for spec,shift in [('spec2',E.BSYM),('spec1',E.CSYM)]:
        entry=new['per_attachment'][spec]
        assert not entry['cut1_numerator'] and not entry['cut2_numerator']
        t=E.Integrator([[0,0,0,0],shift])
        un=parse_poly(md,entry['unmarked_numerator'])
        assert not E.integrate_poly(S,un,t.un_div)
        assert not E.integrate_poly(S,un,t.un_div2)
    E.dump(E.OUT/'covariant_bb_g2_free_ward.json',records)

if __name__=='__main__':
    run()
