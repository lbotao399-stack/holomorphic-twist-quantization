"""Match the finite marked sigma graphs to the two transport equations."""
import gzip
import sympy as s
from covariant_transport import HERE,se,hx,data,basis,OpModes,MODES,json

def run():
    md=OpModes(MODES);S=md.S;M=hx.HoloSolver(md,['p1','p2']);sig=s.Symbol('sigma')
    O=json.load((se.OUT/'opsig_b_b_matter.json').open())['delta_cut_finite[all]']
    B=json.load((se.OUT/'s0sig_b_b_matter_cut.json').open())['delta_s1P_cut_finite[all]']
    marked=[json.load(gzip.open(HERE/'data'/f'covariant_marked_{k}.json.gz','rt')) for k in ('O','B')]
    def derivative(rows,part):
        return data.parse(md,[dict(fields=row['fields'],coefficient=str(s.diff(s.sympify(row['coefficient']),sig))) for row in rows],part=part)
    parts=json.load((se.OUT/'opsig_b_b_matter.json').open())['per_variant']
    H=[md.S.derivation(md.lifted(se.DATA,'h',[p])[0],1) for p in ('p1','p2')]
    pi1=se.E.pi_automorphism(md,['p1'])
    attachments=[]
    result={}
    for part in data.PARTS:
        word,bracket=(derivative(row,part) for row in (O,B))
        u,v=[data.parse(md,[dict(fields=k,coefficient=val) for k,val in a['total']],part=part) for a in marked]
        assert not u
        assert not S.clean(S.sub(M.M(v),bracket))
        rem=S.clean(S.add(word,v))
        assert not M.M(rem)
        F,cls,ok=M.primitive(rem);assert ok and not cls
        F=basis.symmetrize(md,F)
        assert not S.clean(S.sub(S.sub(M.M(F),v),word))
        first=M.K(rem)
        attached={}
        if part in ('rat','log3_2'):
            graphs=[('ordinary',k,derivative(row['fin'],part)) for k,row in parts.items() if 'fin' in row]
            graphs += [('marked',[kind,ins,c,m],data.parse(md,[dict(fields=k,coefficient=val)
                         for k,_,val,_ in rr],part=part)) for kind,ins,c,m,rr in marked[1]['cuts'] if rr]
            for family,key,state in graphs:
                for leg,edge in enumerate((H[0](state),pi1(H[1](state))),1):
                    row=basis.symmetrize(md,edge)
                    if row:
                        attachments.append([part,family,key,leg,se.show(md,row)])
                        attached=S.add(attached,row)
            assert not S.clean(S.sub(basis.symmetrize(md,first),attached))
            assert not S.clean(S.sub(M.M(attached),rem))
            F=S.clean(attached)
        # Determine whether the local completion can be read just by attaching
        # one free fibre propagator to the two external legs of the graph sum.
        simple=not S.clean(S.sub(M.M(first),rem))
        print(part,'bare',len(u),len(v),'external contact',len(F),'single fibre contraction',simple,flush=True)
        result[part]=dict(bare_word=se.show(md,u),bare_variation=se.show(md,v),contact_defect=se.show(md,rem),
               finite_contact_word=se.show(md,F),single_fibre_suffices=simple)
    with gzip.GzipFile(filename=str(HERE/'data/covariant_external_contacts.jsonl.gz'),mode='wb',mtime=0) as f:
        for row in attachments:f.write((json.dumps(row,separators=(',',':'))+'\n').encode())
    (HERE/'covariant_marked_match.json').write_text(json.dumps(result,indent=1)+'\n')
if __name__=='__main__':run()
