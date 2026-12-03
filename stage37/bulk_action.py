"""Absorb the computed free-closed cubic term into the finite action along the segment."""
from collections import Counter
from pathlib import Path
from functools import lru_cache
import argparse,gzip,json
import sympy as s
from marked_bulk import sm,cp,modes
from bulk_family import names_to_mono,ext_apply,clean
from bulk_cubic import graft
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'stage31/oneloop'))
import ol_engine as ol
HERE=Path(__file__).resolve().parent

def run(work):
    base=work/'bulk-polynomial';out=[]
    for seg in (1,2):
        r=json.load((base/f'identity_3_{seg}.json').open())
        md=modes({},{p:tuple(map(s.sympify,v)) for p,v in r['momentum'].items()},{p:(0,1) for p in r['momentum']})
        M=ol.free_derivation(md,list(r['momentum']))
        def load(rows):
            ans=Counter()
            for labels,txt in rows:
                k,sgn=names_to_mono(md,labels);ans[k]+=sgn*s.sympify(txt)
            return clean(ans)
        rem=load(r['coupling_remainder'])
        finite={}
        for k,v in rem.items():
            pol=s.Poly(v,sm.T);finite[k]=s.expand(sum(a*sm.T**(n+1)/(n+1) for (n,),a in pol.terms()))
        assert all(v.subs(sm.T,0)==0 for v in finite.values())
        assert not ext_apply(M,finite)
        F=load(r['F']);J=load(r['J']);D=load(r['ordinary']);B=load(r['marked'])
        F=clean({k:F.get(k,0)+finite.get(k,0) for k in set(F)|set(finite)})
        def residual(lhs,*rhs):
            return clean({k:lhs.get(k,0)-sum(v.get(k,0) for v in rhs) for k in set(lhs).union(*rhs)})
        assert not residual(D,ext_apply(M,F),load(r['graft_quadratic_F']))
        assert not residual(B,ext_apply(M,J),{k:s.diff(v,sm.T) for k,v in F.items()},load(r['graft_quadratic_J']))
        r['finite_action_variation_integrated']=[[md.describe(k),str(v)] for k,v in sorted(finite.items())]
        r['finite_action_F_matched']=[[md.describe(k),str(v)] for k,v in sorted(F.items())]
        r['family_remainder_after_absorption']=[]
        endpoint=clean({k:v.subs(sm.T,1) for k,v in F.items()}) if seg==1 else {}
        assert not ext_apply(M,endpoint)
        assert not clean({k:v.subs(sm.T,1) for k,v in D.items()})
        joined=clean({k:v-endpoint.get(k,0) for k,v in F.items()})
        r['finite_action_F_joined']=[[md.describe(k),str(v)] for k,v in sorted(joined.items())]
        assert not clean({k:v.subs(sm.T,1) for k,v in joined.items()})
        assert not residual(D,ext_apply(M,joined),load(r['graft_quadratic_F']))
        assert not residual(B,ext_apply(M,J),{k:s.diff(v,sm.T) for k,v in joined.items()},load(r['graft_quadratic_J']))
        print(seg,len(F),len(J),len(finite),'both polynomial identities hold',flush=True)
        out.append(dict(segment=seg,legs=3,**r))
        q=json.load((work/f'ordinary-symbolic/identity_2_{seg}.json').open())
        out.append(dict(segment=seg,legs=2,**q))
    with gzip.GzipFile(filename=str(HERE/'data/local_action.jsonl.gz'),mode='wb',mtime=0) as fp:
        for row in out:fp.write((json.dumps(row,separators=(',',':'))+'\n').encode())
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('work',type=Path);a=p.parse_args();run(a.work)
