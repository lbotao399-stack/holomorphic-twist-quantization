#!/usr/bin/env python3
"""Read exact barred quadruple cuts from the linear antifield word journal."""
from argparse import ArgumentParser
from collections import defaultdict
from importlib.machinery import SourceFileLoader
from itertools import combinations, permutations, accumulate
from pathlib import Path
from hashlib import sha256
import json
import sympy as S

H=Path(__file__).resolve().parent
T=SourceFileLoader('transfer',str(H/'check-open-derivative-g5-transfer-master-labels.py')).load_module()
TARGETS=('box_3_10_10_13_17_30','box_5_13_15_30_30_14','box_5_14_15_17_30_13')
CONTROLS=('box_4_10_15_22_13_39','box_5_13_20_30_39_15','box_5_15_20_22_39_13')

def routes(point, word):
    return tuple(accumulate((point[i] for i in word),T.plus,initial=T.ZERO))

def census(point, names):
    out={k:[] for k in names}
    for w in permutations(range(5)):
        r=routes(point,w)
        for ix in combinations(range(6),4):
            k=T.label(tuple(r[i] for i in ix))
            if k in out:
                assert ix[0]==0 and ix[-1]==5
                out[k].append((w,ix))
    assert all(out.values())
    return out

def linear_system(r,ix):
    a=S.Matrix(r[ix[0]])
    U=S.Matrix.hstack(*(S.Matrix(r[i])-a for i in ix[1:]))
    G=U.T*U
    v=U*G.inv()*S.Matrix([-U[:,i].dot(U[:,i])/2 for i in range(3)])
    n,=U.T.nullspace()
    q=-v.dot(v)/n.dot(n)
    return a,v,n,q,G.det()

def cut(r,ix,ts):
    a,v,n,q,det=linear_system(r,ix)
    def mul(p,t):
        b,c=p;d,e=t
        return b*d+c*e*q,b*e+c*d
    den=(S.S.One,S.S.Zero)
    for j,rj in enumerate(r):
        if j in ix:continue
        s=S.Matrix(rj)-a
        h=(s.dot(s)+2*v.dot(s),2*n.dot(s))
        assert h[0] or h[1]
        den=mul(den,h)
    v=v-a
    powers=[]
    for x,y in zip(v,n):
        p=[(S.S.One,S.S.Zero)]
        for _ in range(7):p.append(mul(p[-1],(x,y)))
        powers.append(p)
    b=c=0
    for e,h,k,z in ts:
        if h or k:continue
        p=(S.sympify(z),S.S.Zero)
        for t,j in enumerate(e):p=mul(p,powers[t][j])
        b+=p[0];c+=p[1]
    d,e=den
    return S.expand((b*d-c*e*q)/(d*d-e*e*q)),det

def main():
    p=ArgumentParser()
    p.add_argument('journal',type=Path)
    p.add_argument('baseline',type=Path)
    p.add_argument('receipt',type=Path)
    p.add_argument('--target-journal',type=Path,help='Optional disjoint targeted Wick words, checked against every available whole word')
    a=p.parse_args()
    reference=json.loads(a.baseline.read_text())
    prior=reference['box']['unreachable_signed_curvature_coefficients']
    targets=tuple(sorted(prior))
    assert set(TARGETS)<=set(targets)
    primary=census(T.PRIMARY,targets)
    names={}
    for k,items in primary.items():
        ll={T.label(tuple(routes(T.CONTROL,w)[j] for j in ix)) for w,ix in items}
        c,=ll
        names[k]=c
    assert tuple(names[k] for k in TARGETS)==CONTROLS
    assert len(set(names.values()))==len(targets)
    control=census(T.CONTROL,names.values())
    for k,c in names.items():
        assert primary[k]==control[c]
        for w,ix in primary[k]:
            assert cut(routes(T.CONTROL,w),ix,[])[0]==0
    raw=a.journal.read_bytes()
    assert raw.endswith(b'\n')
    supports=defaultdict(list)
    for key,items in primary.items():
        for w,ix in items:
            supports[routes(T.PRIMARY,w)].append((key,w,ix))
    rows=[]
    coefficients=defaultdict(lambda:S.S.Zero)
    words=[]
    whole={}
    for line in raw.splitlines():
        _,r=json.loads(line)
        key=tuple(r[:5])
        assert key not in whole
        whole[key]=r
    if a.target_journal:
        prefix=a.target_journal.read_bytes()
        assert prefix.endswith(b'\n')
        for line in prefix.splitlines():
            _,r=json.loads(line)
            j=tuple(r[:5])
            if j in whole:
                assert r[6]==[v for v in whole[j][6] if tuple(map(tuple,v[0])) in supports],j
            else:
                whole[j]=r
    for (g,ch,ext,word,kind),(_,_,_,_,_,count,ws) in sorted(whole.items()):
        assert g==5 and not ext and len(word)==5 and kind=='raw'
        words.append((ch,word))
        for r,ts in ws:
            r=tuple(map(tuple,r))
            for k,w,ix in supports[r]:
                z,det=cut(r,ix,ts)
                rows.append([ch,word,k,''.join(map(str,w)),list(ix),str(det),str(z)])
                coefficients[ch,k]+=z
    out={'journal_sha256':sha256(raw).hexdigest(),'words':sorted(words),'cut_rows':sorted(rows),
         'signed_barred_coefficients':{ch:{k:str(S.expand(coefficients[ch,k])) for k in targets} for ch in sorted({ch for ch,_ in words})},
         'primary_and_control_exact_route_matches':sum(map(len,primary.values())),'baseline_path':a.baseline.name}
    out['residual_with_present_words']={k:str(S.expand(S.sympify(prior[k])+sum(z for (ch,l),z in coefficients.items() if l==k))) for k in targets}
    out['control_labels']=names
    if a.target_journal:out['target_journal_sha256']=sha256(prefix).hexdigest()
    out['minus_status']='complete' if sum(ch.startswith('rigid-minus/') for ch,_ in words)==5 else 'incomplete'
    a.receipt.write_text(json.dumps(out,indent=2)+'\n')
    print('words',len(words),'cuts',len(rows),out['signed_barred_coefficients'],flush=True)

if __name__=='__main__':main()
