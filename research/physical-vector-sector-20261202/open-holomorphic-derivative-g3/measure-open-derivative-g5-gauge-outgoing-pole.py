#!/usr/bin/env python3
"""Finish gauge-outgoing UV residues without waiting for tensor reduction."""
from argparse import ArgumentParser
from hashlib import sha256
from importlib.machinery import SourceFileLoader
from multiprocessing import Pool
from pathlib import Path
import json

H=Path(__file__).resolve().parent
def load(n):return SourceFileLoader(n,str(H/(n+'.py'))).load_module()
W=load('replay-open-derivative-g5-ordinary-outgoing-wick')
C,J,S=W.C,W.J,W.S
P=load('shard-open-derivative-g5-gaugino-antifield').PrefixBarred.run
FAMILY='gauge'
G=5
PARTS=4

def key(r):return tuple(r[0]),r[1],r[2]
def normalized(value):
    value=S.expand(S.sympify(value))
    return str(value) if value != 0 and value.is_zero is not True else '0'

def residue(row):
    return [normalized(sum(S.sympify(x[i]) for x in row[6])) for i in (2,3)]
class AngularDegreeGuard(C.G.R):
    """Discard terms below the radial UV logarithm; retain all contractions at and above it."""

    def evaluate(self, terms, legs, lines, assign, ext, res):
        # A numerator derivative on an exterior leg is independent of loop
        # momentum. An internal Majorana propagator supplies at most one
        # loop component (barred or hatted); all other propagators supply none.
        degree = sum(terms[i].slots[a].f == "L" for (i,a),_ in lines)
        degree += sum((i,a) not in assign for i,t in enumerate(terms)
                      for a in (*t.mom_slots, *(pair[0] for pair in t.hat_mom)))
        if degree >= 2*len(lines)-4:
            super().evaluate(terms, legs, lines, assign, ext, res)


def work(arg):
    (word,order,valence),k=arg
    verts,source=C.vertices_and_source(FAMILY)
    src=J.B.Vertex(source.name,[x for x in source.terms if x.order==order and len(x.slots)==valence],0)
    seq=tuple(verts[z] for z in word)
    mom,pol,col=C.settings(G,False)
    ext=[('L' if i==0 else 'V',i,l) for i,l in enumerate('CDEFG')]
    e=AngularDegreeGuard(mom,pol,col,True)
    e.exterior_partition=(PARTS,k)
    P(e,src,seq,ext,order=G)
    result=[normalized(sum(J.dyadic(t.get(i,0)) for t in e.rows.values())*
            (1 if i==0 else -2)/J.M.P.D.ANGULAR_SCALE) for i in (0,1)]
    return [word,order,valence],k,result

def main():
    p=ArgumentParser()
    for k in ('raw_words','raw_fragments','low_summary','uv_journal','output'):
        p.add_argument(k,type=Path)
    p.add_argument('--workers',type=int,default=1)
    p.add_argument('--all-angular',action='store_true',
                   help='Directly replay all fragments, including raw-bank fragments')
    a=p.parse_args()
    vs,src=C.vertices_and_source(FAMILY)
    active=[(FAMILY,G,False,*q) for q in C.jobs(G,FAMILY) if len(q[0])+1 in (5,6)
            and C.species_paths(vs,src,*q,G,1)]
    assert len(active)==40
    rawsig=sha256(repr(("all-exterior-colors-pinned-v1",active)).encode()).hexdigest()
    fragsig=sha256(repr((rawsig,PARTS,'first-vector-partition-v1')).encode()).hexdigest()
    uvsig=sha256((fragsig+'-cartesian-uv-only-v1').encode()).hexdigest()
    words={q[3:] for q in active}; complete={}; bank={}; fresh={}
    for line in a.raw_words.read_text().splitlines():
        h,r=json.loads(line);k=key(r)
        assert h==rawsig and k in words and k not in complete
        complete[k]=residue(r)
    for line in a.raw_fragments.read_text().splitlines():
        h,k,r=json.loads(line);q=key(r),k
        assert h==fragsig and q[0] in words and 0<=k<PARTS and q not in bank
        bank[q]=residue(r)
    if a.uv_journal.exists():
        for line in a.uv_journal.read_text().splitlines():
            h,r,k,z=json.loads(line);q=key(r),k
            z=list(map(normalized,z))
            assert h==uvsig and q[0] in words and 0<=k<PARTS and q not in fresh
            if q in bank:assert z==bank[q],(q,z,bank[q])
            fresh[q]=z
    active_keys={(w,k) for w in (words if a.all_angular else words-complete.keys()) for k in range(PARTS)}
    todo=sorted(active_keys-fresh.keys()-(set() if a.all_angular else bank.keys()))
    if todo:
        with Pool(a.workers) as pool,a.uv_journal.open('a',buffering=1) as fw:
            for r,k,z in pool.imap_unordered(work,todo,chunksize=1):
                if (key(r),k) in bank:assert z==bank[key(r),k],(r,k,z,bank[key(r),k])
                fresh[key(r),k]=z
                fw.write(json.dumps([uvsig,r,k,z],separators=(',',':'))+'\n')
                print('UV-only',r,k,z,flush=True)
    if a.all_angular:assert set(fresh)==active_keys
    joined=bank|fresh
    out={}
    for w in sorted(words):
        uvs=[joined[w,k] for k in range(PARTS) if (w,k) in joined]
        if len(uvs)==PARTS:
            z=[str(S.expand(sum(S.sympify(v[i]) for v in uvs))) for i in (0,1)]
            if w in complete:assert z==complete[w],(w,z,complete[w])
            out[w]=z
        else:out[w]=complete[w]
    high=[S.expand(-sum(S.sympify(z[i]) for z in out.values())/4) for i in (0,1)]
    low=json.loads(a.low_summary.read_text())
    both=[str(S.expand(z+S.sympify(low[k]))) for z,k in zip(high,('pole','explicit_hat_finite'))]
    o={'scope':'UV-only; no finite barred spin projection or Ward fit',
       'high_words':len(out),'angular_journal_fragments':len(fresh),
       'angular_fragments_cross_checked_with_raw':len(fresh.keys()&bank.keys()),
       'literal_high_pole':str(high[0]),'literal_high_explicit_hat_finite':str(high[1]),
       'literal_full_pole':both[0],'literal_full_explicit_hat_finite':both[1],
       'words':[list(w)+out[w] for w in out]}
    a.output.write_text(json.dumps(o,indent=2)+'\n')
    print({k:v for k,v in o.items() if k!='words'},flush=True)
if __name__=='__main__':
    main()
