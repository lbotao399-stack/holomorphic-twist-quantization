"""Independent rational-momentum replay of symbolic cut coefficients, and quadratic heat contacts."""
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
import argparse,gzip,json
import sympy as s
from bulk_cubic import graft
from marked_bulk import cp,sm
from bulk_family import clean,analyze
HERE=Path(__file__).resolve().parent

def check(work):
    raw=work/'bulk-polynomial'
    p={p:tuple(map(s.Integer,v)) for p,v in json.load((work/'bulk-sparse/bulk_3_1_0.json').open())['momenta'].items()}
    sub=dict(zip(cp.ring.BASE[4:12],(*p['p1'],*p['p2'])))
    @lru_cache(None)
    def point(txt):return s.expand(s.sympify(txt).xreplace(sub))
    checked=0
    for i in range(4):
        a=json.load((raw/f'bulk_3_1_{i}.json').open())['marked']
        b=json.load((work/f'bulk-sparse/bulk_3_1_{i}.json').open())['marked']
        for k,rows in a.items():
            x={(tuple(r[0]),j):point(r[2+j]) for r in rows for j in range(3)}
            y={(tuple(r[0]),j):point(r[2+j]) for r in b[k] for j in range(3)}
            assert clean(x)==clean(y),(i,k);checked+=len(set(x)|set(y))
        for label,folder in [('sym',raw),('ref',work/'ordinary-bulk')]:
            rows=json.load((folder/f'ordinary_3_1_{i}.json').open())
            vals=clean({(r[0],tuple(r[1])):point(r[3]) for r in rows})
            if label=='sym':sv=vals
            else:assert sv==vals,i
            checked+=len(vals) if label=='ref' else 0
    print('pointwise cubic coefficients',checked,flush=True)
    out={}
    for seg in [1,2]:
        qq=work/'ordinary-symbolic'
        blocks=json.load((qq/f'bulk_power_{seg}.json').open())
        total=defaultdict(int);marks=defaultdict(int)
        for row in blocks:
            for f,a,b in row['poles']:
                assert point(b)==0
                (total if row['mark'] is None else marks)[tuple(f)]+=s.sympify(a)
        total,marks=clean(total),clean(marks);assert not marks
        if seg==1:
            anchor=json.load((HERE.parent/'stage31/oneloop/out/step0_bubbles_matter.json').open())
            ref={tuple(z.replace('(-p1)','(p2)') for z in r['fields']):s.sympify(r['coefficient']) for r in anchor['G_1/eps_coefficient_B']}
            assert {k:2*v.subs(sm.T,0) for k,v in total.items()}==ref
        def entries(poly): return [[list(k),str(v)] for k,v in poly.items()]
        qt=entries(total);cubic={k:tuple(map(s.sympify,v)) for k,v in json.load((raw/f'bulk_3_{seg}_0.json').open())['momenta'].items()}
        heat_terms=graft(qt,cubic,heat=1);r_terms=graft(qt,cubic,kernel='R')
        # Independent quartic tadpole routings and bubble are attached separately.
        sums=[]
        for kernel,heat,reference in [('K',1,heat_terms),('R',0,r_terms)]:
            graphs=[graft([[f,a] for f,a,b in row['poles']],cubic,heat=heat,kernel=kernel) for row in blocks if row['mark'] is None]
            assembled=clean({m:sum(row.get(m,0) for row in graphs) for m in set().union(*graphs)})
            assert clean({m:assembled.get(m,0)-reference.get(m,0) for m in set(assembled)|set(reference)})=={}
            from marked_bulk import modes
            md=modes({},cubic,{k:(0,1) for k in cubic})
            sums.append(dict(kernel=kernel,vertex_rows=[[[md.describe(m),str(s.factor(v))] for m,v in sorted(graph.items())] for graph in graphs],
                  counterterm=[[md.describe(m),str(s.factor(-v))] for m,v in sorted(reference.items())],remainder=[]))
        out[seg]=dict(power=qt,marked_power=entries(marks),cubic_contacts=sums)
    (raw/'verified_contacts.json').write_text(json.dumps(dict(cubic_point_coefficients=checked,segments=out),separators=(',',':'))+'\n')
    import gzip
    target=Path(__file__).resolve().parent/"data"
    with gzip.GzipFile(str(target/"bulk_heat_contacts.json.gz"),"wb",mtime=0) as fp:
        fp.write((raw/"verified_contacts.json").read_bytes())
    with gzip.GzipFile(str(target/"bulk_field_cuts.jsonl.gz"),"wb",mtime=0) as fp:
        for segment in (1,2):
            for legs,source,ordinary_source,graphs in (
                    (2,work/"bulk-symbolic",work/"ordinary-symbolic",2),
                    (3,raw,raw,4)):
                for j in range(graphs):
                    marked=json.loads((source/f"bulk_{legs}_{segment}_{j}.json").read_text())
                    ordinary=json.loads((ordinary_source/f"ordinary_{legs}_{segment}_{j}.json").read_text())
                    record=dict(segment=segment,legs=legs,index=j,groups=marked["groups"],
                                momenta=marked["momenta"],ordinary=ordinary,marked=marked["marked"])
                    fp.write((json.dumps(record,separators=(",",":"))+"\n").encode())

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('work',type=Path);a=p.parse_args();check(a.work)
