"""Assemble the marked bulk cuts and attach the lower local vertices on the same colour face."""
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
import argparse
import gzip
import json
import sys
import sympy as s

from marked_bulk import HERE, cp, modes, sm
from bulk_degrees import families
from bulk_family import names_to_mono

sys.path.insert(0,str(HERE.parent/"stage31/oneloop"))
import ol_engine as ol

z=(0,)*4
b,c=tuple(cp.ring.BASE[4:8]),tuple(cp.ring.BASE[8:12])
logs={s.Symbol('log2'):s.log(2), s.Symbol('log3_2'):s.log(s.Rational(3,2)),
      s.Symbol('log4_3'):s.log(s.Rational(4,3)), s.Symbol('log5_4'):s.log(s.Rational(5,4))}


@lru_cache(None)
def scalar(txt):
    return s.expand_log(s.sympify(txt).xreplace(logs),force=True).expand()


def clean(poly):
    return {k:v for k,a in poly.items() if (v:=s.expand(a))}


def difference(a,*rhs):
    return clean({k:a.get(k,0)-sum(r.get(k,0) for r in rhs) for k in set(a).union(*rhs)})


def compose_coefficients(terms,legnames,momentum):
    # The first two momenta in the quadratic/cubic archives are b,c, with the last dependent.
    subs={}
    for j,leg in enumerate(legnames[:-1]):
        names = b if j==0 else c if j==1 else ()
        subs.update(zip(names,momentum[leg]))
        subs.update(zip(s.symbols(f'p{j+1}_0:4'),momentum[leg]))
    return [(f,scalar(v).xreplace(subs)) for f,v in terms]


class External:
    def __init__(self,n):
        self.n=n
        self.legs=tuple(f'p{i+1}' for i in range(n))
        self.colours={k:(i,(i+1)%n) for i,k in enumerate(self.legs)}
        self.momenta={k:s.symbols(k+'_0:4') for k in self.legs[:-1]}
        self.momenta[self.legs[-1]]=tuple(-sum(values) for values in zip(*self.momenta.values()))
        self.md=modes({},dict.fromkeys(self.legs,z),self.colours)

    def rows(self,poly):
        return [[self.md.describe(m),str(v)] for m,v in sorted(poly.items())]

    def load(self,rows):
        result=defaultdict(int)
        for fields,v in rows:
            m,sign=names_to_mono(self.md,fields)
            result[m]+=sign*scalar(v)
        return clean(result)

    def derivative(self,poly):
        result=defaultdict(int)
        # Only the varied external leg supplies momentum to this free vertex.
        for leg in self.legs:
            vals=dict.fromkeys(self.legs,z);vals[leg]=b
            md=modes({},vals,self.colours)
            differential=ol.free_derivation(md,[leg])
            sub=dict(zip(b,self.momenta[leg]))
            for m,cf in poly.items():
                for target,v in differential({m:cp.Exact.const(1)}).items():
                    result[target]+=cf*v.sym().xreplace(sub)
        return clean(result)

    def graft(self,terms,arity):
        if not terms:return {}
        total=defaultdict(int)
        for i in range(self.n):
            order=self.legs[i:]+self.legs[:i]
            at,other=order[:arity-1],order[arity-1:]
            colours=self.colours|{'h':(self.colours[at[-1]][1],self.colours[at[0]][0])}
            template=dict.fromkeys((*self.legs,'h'),z)
            if arity==3:
                template.update({at[0]:b,at[1]:c,'h':tuple(-x-y for x,y in zip(b,c))})
            md=modes({},template,colours)
            base=(md.vertex if arity==3 else md.quartic)((*at,'h'))
            edge=md.edge('h')
            subs=dict(zip((*b,*c),(*self.momenta[at[0]],*self.momenta[at[1]])))
            slot=(*other,'-h')
            momenta=self.momenta|{'-h':tuple(map(sum,zip(*(self.momenta[k] for k in at))))}
            rename={f'p{j+1}':k for j,k in enumerate(slot)}
            for fields,cf in compose_coefficients(terms,slot,momenta):
                if cf==0:continue
                names=[]
                for lab in fields:
                    prop,old=lab[:-1].split('(')
                    names.append(f'{prop}({rename[old]})')
                m,sign=names_to_mono(md,names)
                values=cp.MC.physical_heat(md,edge,base,{m:cp.Exact.const(1)})
                for target,v in values.items():
                    total[target]+=sign*cf*v.sym().xreplace(subs)
        return clean(total)

    def cut_graphs(self,work,seg):
        D=defaultdict(int);B=defaultdict(int);rows=[]
        for j,groups in enumerate(families(self.n)):
            for d in range(4 if self.n==4 else 1):
                path=work/f'ring_{seg}_{self.n}_{d}_{j:02}.json.gz'
                with gzip.open(path,'rt') as fp:row=json.load(fp)
                assert (row['groups'],row['segment'],row['direction'])==([list(g) for g in groups],seg,d)
                rows.append(row)
                sub=dict(zip(b,self.momenta[self.legs[d-1]])) if d else {}
                for cut,terms in row['values'].items():
                    target=D if cut.endswith('/None') else B
                    for fields,txt in terms:
                        m,sign=names_to_mono(self.md,fields)
                        target[m]+=sign*scalar(txt).xreplace(sub)
        return clean(D),clean(B),rows


def write(path,data):
    with gzip.GzipFile(str(path)+'.tmp','wb',mtime=0) as f:
        for row in data:f.write((json.dumps(row,separators=(',',':'))+'\n').encode())
    Path(str(path)+'.tmp').replace(path)


def tree_coefficients(work,n,seg,lower):
    output=work/f'trees_{seg}_{n}.json.gz'
    if output.exists():return json.load(gzip.open(output,'rt'))
    ext=External(n)
    rec={}
    for arity in (3,4):
        r=lower.get(n-arity+2,{})
        for name in ('J','F'):
            rec[f'{name}{arity}']=ext.rows(ext.graft(r.get(name,[]),arity))
            print(seg,n,name,arity,len(rec[f'{name}{arity}']),flush=True)
    with gzip.open(str(output)+'.tmp','wt') as f:json.dump(rec,f,separators=(',',':'))
    Path(str(output)+'.tmp').replace(output)
    return rec


def run(work,seg,trees_only):
    with gzip.open(HERE/'data/local_action.jsonl.gz','rt') as fp:
        lower={r['legs']:{'F':r.get('finite_action_F_joined',r['F']),'J':r['J']}
               for r in map(json.loads,fp) if r['segment']==seg}
    records=[];parents=[]
    reference=next(r for r in map(json.loads,gzip.open(HERE/'data/four_field_local.jsonl.gz','rt')) if r['segment']==seg)
    for n in (4,5,6,7):
        ext=External(n)
        tg=tree_coefficients(work,n,seg,lower)
        if trees_only:return
        trees={k:ext.load(v) for k,v in tg.items()}
        D,B,rows=ext.cut_graphs(work,seg) if n<=6 else ({},{},[])
        parents.extend(rows)
        # The marked representative above cubic order has J=0. Determine the
        # finite action by integrating the *calculated* marked remainder.
        # Matching the first segment at t=1 fixes the integration constant.
        dF=difference(B,trees['J3'],trees['J4'])
        F={}
        for k,v in dF.items():
            p=s.Poly(v,sm.T)
            F[k]=sum(a*(sm.T**(d+1)-(1 if seg==1 else 0))/(d+1) for (d,),a in p.terms())
        F=clean(F)
        ordres=difference(D,ext.derivative(F),trees['F3'],trees['F4'])
        markres=difference(B,{k:s.diff(v,sm.T) for k,v in F.items()},trees['J3'],trees['J4'])
        lower[n]={'F':ext.rows(F),'J':[]}
        print(seg,n,'ordinary',len(D),'marked',len(B),'F',len(F),'ordinary remainder',len(ordres),'marked remainder',len(markres),flush=True)
        if n==4:
            atzero=dict.fromkeys((v for k in ext.legs[:-1] for v in ext.momenta[k]),0)
            check=difference(clean({k:v.xreplace(atzero) for k,v in F.items()}),ext.load(reference['F']))
            assert not check, ('quartic endpoint or constant',len(check))
        assert not ordres and not markres, (seg,n,ext.rows(ordres)[:2],ext.rows(markres)[:2])
        records.append(dict(segment=seg,legs=n,ordinary=ext.rows(D),marked=ext.rows(B),**tg,
                            F=ext.rows(F),J=[],ordinary_remainder=[],marked_remainder=[]))
    assert not lower[6]['F'] and not lower[7]['F']
    write(HERE/'data'/f'higher_bulk_cuts_{seg}.jsonl.gz',parents)
    write(HERE/'data'/f'higher_local_{seg}.jsonl.gz',records)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('directory',type=Path);p.add_argument('segment',type=int)
    p.add_argument('--trees-only',action='store_true');a=p.parse_args();run(a.directory,a.segment,a.trees_only)
