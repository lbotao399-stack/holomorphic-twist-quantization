"""Planar two-site diagrams including quadratic curvatures and quartic tadpoles.

Two external outputs are projected onto the four letters. At zero external
momentum we integrate every numerator over the two loop momenta, retaining
the coefficient of proper-time scaling degree zero. The two remaining
loop directions are fixed by chords complementary to a spanning tree.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations,product
from math import factorial
from pathlib import Path
import argparse,gzip,json
import sympy as s
import polynomial_wick as w
import two_letter as tl
import marked_fan as fan
sm,ml,gr=fan.SM,fan.ML,fan.GR
HERE=Path(__file__).resolve().parent

def catalog(spectator=None):
    result=[]
    for arity in ((2,) if spectator else (2,3,4)):
        for g,emb in tl.diagrams(arity,True,spectator):
            result.append((arity,g,emb))
    return result

def source(md,word,parts):
    from covd_pairs import SPLUS
    S=md.S
    def V(i,mode):
        return {(md.idx[mode]*gr.MC.NP+mu,):gr.Exact.const(v) for mu,v in enumerate(SPLUS[i]) if v}
    op=md.letter('g','p0','');slots=iter(range(sum(parts)))
    factors=[]
    for site,(letter,size) in enumerate(zip(word,parts),1):
        if size == 0:
            mode = f"p{site}"
            projected = gr.QP.projector(md)(md.letter(letter,mode,''))
            keep = set(gr.QP.LETTER_REP.values())
            factors.append({m:v for m,v in projected.items() if len(m)==1 and m[0]%gr.MC.NP in keep})
            continue
        m=md.dart_mode['O',f'X{next(slots)}']
        if size==1:factors.append(md.letter(letter,m,''))
        else:
            n=md.dart_mode['O',f'X{next(slots)}']
            comm=S.sub(S.mul(V(0,m),V(1,n)),S.mul(V(1,m),V(0,n)))
            factors.append(S.scale(gr.Exact.const(s.I/2)*gr.MC.GAUGE,comm))
    for f in reversed(factors):op=S.mul(f,op)
    if S.parity(op):op=S.mul({(md.eta,):gr.Exact.const(1)},op)
    return op

@lru_cache(None)
def wick_pairs(powers):
    # Monomials in the three entries of the inverse quadratic form / 2.
    ids=tuple(i for i,n in enumerate(powers) for _ in range(n))
    if not ids:return {(0,0,0):1}
    i=ids[0];out=defaultdict(int)
    for j in set(ids[1:]):
        if i%4!=j%4:continue
        tail=list(powers);tail[i]-=1;tail[j]-=1
        for cov,weight in wick_pairs(tuple(tail)).items():
            ex=list(cov);ex[i//4+j//4]+=1
            out[tuple(ex)]+=weight*ids[1:].count(j)
    return out

@lru_cache(None)
def holomorphic_moment(powers):
    # Momenta in (+1,+2,-1,-2) order in each loop. The two negative
    # components have zero mean on the external holomorphic plane.
    minus=next((j for j in (2,3,6,7) if powers[j]),None)
    if minus is None:
        return {(0,0,0,powers[0],powers[1],powers[4],powers[5]):1}
    weight=2 if minus%4==2 else -2
    out=defaultdict(int)
    for plus in (3-minus%4,7-minus%4):
        if not powers[plus]:continue
        reduced=list(powers);reduced[minus]-=1;reduced[plus]-=1
        for ex,v in holomorphic_moment(tuple(reduced)).items():
            key=list(ex);key[plus//4+minus//4]+=1
            out[tuple(key)]+=weight*powers[plus]*v
    return out

def run(work,seg,indices,plane=False,spectator=None,general_plane=False):
    import sys
    sys.path.insert(0,str(HERE.parent/'stage35/ch06_explicit'))
    diags=catalog(spectator); keys=ml.install(seg,sm.T,'twosite_symbolic_')
    outs={v:k for k,v in gr.QP.LETTER_REP.items()}
    p=(0,)*4
    work.mkdir(exist_ok=True,parents=True)
    manifest=[dict(arity=a,**tl.manifest(g,e)) for a,g,e in diags]
    for idx in indices or range(len(diags)):
        projection = 'general' if general_plane else ('plane' if plane else 'site')
        prefix = projection + ('_'+spectator if spectator else '')
        target=work/(prefix+f'_{seg}_{idx:03}.json.gz')
        if target.exists():continue
        arity,G,emb=diags[idx];es=[(a[0],b[0]) for a,b in G['matching']]
        chords=next(c for c in combinations(range(len(es)),2) if tl.TP.connected(['O']+G['inter'],[e for j,e in enumerate(es) if j not in c]))
        q=tuple(sm.ring.BASE[:8]);pres={chords[0]:q[:4],chords[1]:q[4:]}
        p1=p2=p
        if plane or general_plane:
            sigma=s.Matrix([[gr.MC.SIG[mu][i,j] for mu in range(4)] for i,j in product(range(2),repeat=2)])
            assert sigma*sigma.T==s.Matrix([[0,0,0,-2],[0,0,2,0],[0,2,0,0],[-2,0,0,0]])
            frame=sigma.inv()
            pres={ch:tuple(frame*s.Matrix(q[4*i:4*i+4])) for i,ch in enumerate(chords)}
            if general_plane:
                # All four incoming holomorphic components are independent.
                p1=tuple(frame[:,:2]*s.Matrix(sm.ring.BASE[8:10]))
                p2=tuple(frame[:,:2]*s.Matrix(sm.ring.BASE[10:12]))
            else:
                p1=tuple(frame[:,0]*sm.ring.BASE[8]);p2=tuple(frame[:,1])
        g=gr.Graph(G,emb,pres,p1,p2,keys=());md=g.md;labs=g.labels
        unit=[[int(i==j) for i in range(4)] for j in range(4)]
        _,mom,_=gr.route(G,dict(zip(chords,unit[:2])),unit[2],unit[3])
        route=[list(map(int,mom[e][:2])) for e in labs]
        offsets=[list(map(int,mom[e][2:])) for e in labs]
        # A directly emitted V_+ at a nonlinear site vanishes under the output projection.
        proj=gr.QP.projector(md);from covd_pairs import SPLUS
        for mode in ('p1','p2'):
            for row in SPLUS:
                pv=proj({(md.idx[mode]*gr.MC.NP+i,):gr.Exact.const(v) for i,v in enumerate(row) if v})
                assert not any(k[0]%gr.MC.NP in outs for k,cf in pv.items() if cf)
        kernels={}
        for e in labs:
            E=g.E[e];d,r,m=[ml.derivation(md,k,e,a) for k,a in zip(keys,(1,1,0))]
            kernels[e]={'P':ml.op_P(md,E,d),'K':ml.op_cut(md,E),'M':ml.op_Pprime(md,E,m),'R':ml.op_P(md,E,r)}
        wick=w.PolynomialWick(md,kernels,gr.Exact,gr.MC.NP)
        steps=[([(m,w.from_exact(x)) for m,x in g.V[v].items()],tuple(g.after[v])) for v in g.order]
        seq=sm.application_order(g)
        records=[];count=0
        for word in product(gr.LET,repeat=2):
            if spectator:
                active = 1 if spectator == "left" else 0
                allowed = [(0,2) if active == 1 else (2,0)] if word[active] == "b" else []
            else:
                allowed = product(*(range(1,3) if l=='b' else (1,) for l in word))
            for parts in allowed:
                if sum(parts)!=arity:continue
                op=source(md,word,parts)
                for c,m in product(labs,repeat=2):
                    choice=dict.fromkeys(labs,'P');sgn=g.sign
                    if m==c:choice[c]='R';sgn=-sgn
                    else:
                        choice[c]='K';choice[m]='M';sgn*=(-1)**(seq.index(m)<seq.index(c))
                    count+=1
                    for mon,pol in wick.evaluate(op,steps,choice).items():
                        mo={md.modes[k//gr.MC.NP]:k for k in mon if k!=md.eta}
                        order=([md.eta] if md.eta in mon else [])+[mo[p] for p in ('p1','p2','p0')]
                        sig=sgn*(-1)**sum(md.S.par[i]*md.S.par[j] for n,i in enumerate(mon) for j in mon[n+1:] if order.index(i)>order.index(j))
                        coeff=defaultdict(lambda:w.zero)
                        for ex,z in pol.terms():
                            if plane or general_plane:
                                if sum(ex[j] for j in (2,3,6,7))!=len(labs)-4:continue
                                terms=holomorphic_moment(ex[:8])
                            else:
                                if sum(ex[:8])!=2*(len(labs)-4):continue
                                terms=wick_pairs(ex[:8])
                            for power,n in terms.items():
                                # The aligned frame factors the first external scale out of
                                # the first dotted means. General means carry both momenta.
                                extra=list(ex[8:])
                                if plane:extra[0]+=power[3]+power[5]
                                coeff[power]+=w.ctx.term(sig*n*z,(0,)*8+tuple(extra))
                        out=[[*map(int,a),str(w.to_sym(v))] for a,v in sorted(coeff.items()) if v]
                        if out:
                            records.append([*word,*parts,c,m,outs[mo['p1']%gr.MC.NP],outs[mo['p2']%gr.MC.NP],out])
        tmp=target.with_suffix('.tmp')
        with gzip.open(tmp,'wt') as fp:json.dump(dict(index=idx,graph=manifest[idx],chords=chords,route=route,
                    offsets=offsets,placements_and_inputs=count,segment=seg,moments=records),fp,separators=(',',':'))
        tmp.replace(target)
        print(idx,arity,'checked',count,'nonzero',len(records),flush=True)
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('work',type=Path);ap.add_argument('seg',type=int);ap.add_argument('--indices',type=int,nargs='+')
    frame=ap.add_mutually_exclusive_group()
    frame.add_argument('--plane',action='store_true')
    frame.add_argument('--general-plane',action='store_true')
    ap.add_argument('--spectator',choices=['left','right'])
    args=ap.parse_args();run(args.work,args.seg,args.indices,args.plane,args.spectator,args.general_plane)
