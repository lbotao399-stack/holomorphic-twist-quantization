"""Collect the evaluated graphs without dropping their cut and forest records."""
import argparse,gzip,json,math
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import combinations,product
from pathlib import Path
import sympy as s
from standard_polygons import incidences

HERE=Path(__file__).resolve().parent
DATA=HERE/'data'
DATA.mkdir(exist_ok=True)
def read(p):return json.loads(p.read_text())
def archive(name,rows):
    with gzip.GzipFile(filename=str(DATA/(name+'.jsonl.gz')),mode='wb',mtime=0) as f:
        for r in rows:f.write((json.dumps(r,separators=(',',':'))+'\n').encode())
@lru_cache(None)
def expr(v):return s.sympify(v)
def polygon(folder,reverse=None):
    dirs=[folder]+([reverse] if reverse else [])
    rows=[read(f) for d in dirs for f in sorted(d.glob('*.json'))]
    census=Counter();values=defaultdict(lambda:defaultdict(list));check={}
    for row in rows:
        pair=' '.join(row['input']); boundary=''.join(x[-1] for x in row['boundary'])
        family=(tuple(tuple(v) for v in row['groups']),row['left_curvature'],row['right_curvature'])
        census[pair,boundary]+=1
        values[pair,boundary]
        for cut,mon in row['cut'].items():
            for key,two in mon.items():
                a,b,mu,nu=key.split()
                co=expr(two[1])*(s.Rational(1,3)**((a=='be')+(b=='be')))
                values[pair,boundary][key].append(co)
        check[pair,tuple(row['boundary']),family]=row['cut']
    verified=0
    swap=lambda p:{'p3':'p4','p4':'p3'}.get(p,p)
    for (pair,bd,(gs,l,rt)),cut in check.items():
        if bd.index('p3')>bd.index('p4'):continue
        sb=tuple(swap(p) for p in bd)
        assert census[pair,''.join(x[-1] for x in bd)]==len(list(incidences(pair.split(),bd)))
        sc=check.get((pair,sb,(tuple(tuple(swap(p) for p in g) for g in gs),swap(l),swap(rt))))
        if sc is None:continue
        for k,mon in cut.items():
            swapped={' '.join([a,b,n,m]):v for key,v in mon.items() for a,b,m,n in [key.split()]}
            assert swapped==sc[k]
        verified+=1
    out={}
    for (p,bd),amplitude in sorted(values.items()):
        v={k:str(s.factor(sum(vals))) for k,vals in amplitude.items()}
        out.setdefault(p,{})[bd]={k:a for k,a in v.items() if a!='0'}
    count=sum(len(r['cut']) for r in rows)
    archive('standard_polygons',rows)
    (HERE/'standard_totals.json').write_text(json.dumps(dict(graphs=len(rows),cuts=count,reverse_pairs=verified,totals=out),indent=1)+'\n')
    print('polygons',len(rows),count,'reverse checks',verified,flush=True)
def other(work):
    rows=[read(p) for p in sorted((work/'twoletter-all-exact').glob('pairs*.json'))];count=Counter()
    for r in rows:
        for w,ms in r['values'].items():
            for m,outputs in ms.items():
                count[r['segment'],'marked inputs']+=1
                count[r['segment'],'nonzero output coefficients']+=len(outputs)
        p=work/'twoletter-exact'/f"twoletter_bb_{r['segment']}_{r['index']}.json"
        if p.is_file():
            assert all(v==r['values']['b b'][m].get('b b','0') for m,v in read(p)['values'].items())
    assert len(rows)==40
    archive('two_letter_all',rows)
    archive('two_letter_bb',[read(p) for p in sorted((work/'twoletter-exact').glob('*.json'))])
    gaussian = [read(p) for p in sorted((work/'twoletter-gaussian-exact').glob('gauss*.json'))]
    assert len(gaussian) == 20 and sum(len(q['entries']) for q in gaussian) == 548
    archive('two_letter_gaussian', gaussian)
    print('two letter',count,flush=True)
    vals={}
    bulk=[read(p) for p in sorted((work/'bulk-sparse').glob('*.json'))]
    for row in bulk:
        amps=defaultdict(list)
        for mon in row['marked'].values():
            for fields,_,v,p1,p2 in mon:
                amps[' '.join(fields)].append((expr(v),expr(p1),expr(p2)))
        summed={k:[str(s.factor(sum(x))) for x in zip(*v)] for k,v in amps.items()}
        vals[str(row['groups'])]={k:v for k,v in summed.items() if any(u!='0' for u in v)}
    archive('marked_bulk',bulk)
    (HERE/'bulk_totals.json').write_text(json.dumps(vals,indent=1)+'\n')
    print('bulk',[(k,len(v)) for k,v in vals.items()])
def dr(work):
    defs={'cff':['cff','cL','Lc'],'dff':['dff','dcL','dLc'],'lff':['lff']}
    report={}
    for name,channels in defs.items():
        res=defaultdict(list); census={}
        for ch in channels:
            doc=read(HERE/('dr_'+ch+'.json'))
            census[ch]=doc['counts']
            for word,order,part,group,d1,d2,p,i,j,re,im in doc['terms']:
                res[word,order,d1,d2,p,i,j].append(complex(re,im))
            raw=list(sorted((work/('dr-'+ch)).glob('*.jsonl.gz')))
            assert len(raw)==(103 if ch in ('dff','cff') else 52),(ch,len(raw))
            with open(DATA/('dr_'+ch+'.jsonl.gz'),'wb') as dest:
                for src in raw:dest.write(src.read_bytes())
        def agg(z):return complex(math.fsum(v.real for v in z),math.fsum(v.imag for v in z))
        sums={k:agg(v) for k,v in res.items()}
        finite=[[*k[:4],v.real,v.imag] for k,v in sorted(sums.items()) if k[4:]==(0,0,0) and abs(v)>1e-12]
        remainder=max((abs(v) for k,v in sums.items() if k[4]<0 or (k[4]==0 and any(k[5:]))),default=0)
        report[name]=dict(counts=census,finite=finite,largest_pole_or_mass_log_or_zeta2=remainder)
        print(name,census,finite,remainder,flush=True)
    (HERE/'dr_combined.json').write_text(json.dumps(report,indent=1)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('work',type=Path);p.add_argument('part',choices=['polygon','other','dr']);p.add_argument('--reverse',action='store_true')
    a=p.parse_args()
    if a.part=='polygon':polygon(a.work/'std-polygons',a.work/'std-reverse' if a.reverse else None)
    elif a.part=='other':other(a.work)
    else:dr(a.work)
