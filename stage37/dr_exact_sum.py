"""Sum the exact projected diagrams, retaining each forest and external order."""
from collections import defaultdict,Counter
from fractions import Fraction as Q
from pathlib import Path
import argparse,gzip,json
import dr_ghost as dr
HERE=Path(__file__).resolve().parent
def collect(folder,word,compare=True):
    blocks=sorted(folder.glob('*.jsonl.gz'))
    assert len(blocks)==(len(list(dr.jobs(word)))+15)//16,(word,len(blocks))
    terms=defaultdict(lambda:[Q(0),Q(0)])
    counts=Counter();external=dr.external(word)
    nex=sum(f=='L' for f,_,_ in external)
    for fn in blocks:
        for line in gzip.open(fn,'rt'):
            r=json.loads(line);counts[r['part']]+=1
            for grp,he,order,mon,re,im,cs in r['projected']:
                z,v=Q(re),Q(im)
                for _ in range(nex):z,v=-v/2,z/2
                for w,i in zip(('ABE','EAB','BEA'),cs):
                    for ordercol,n in zip(('CD','DC'),i):
                        if n==0:continue
                        k=(w,ordercol,r['part'],grp,he[0]+int(external[0][0]=='L'),he[1]+int(external[1][0]=='L'),order,*mon)
                        terms[k][0]+=n*z;terms[k][1]+=n*v
    return counts,{k:list(v) for k,v in terms.items() if any(v)}
def summarize(chans):
    out={}
    for word,data in chans.items():
        tot=defaultdict(lambda:[Q(0),Q(0)])
        for k,(a,b) in data.items():
            w,oc,p,g,*he=k
            tot[w,oc,*he][0]+=a;tot[w,oc,*he][1]+=b
        out[word]={k:v for k,v in tot.items() if any(v)}
    return out
def main():
    p=argparse.ArgumentParser();p.add_argument('spec',nargs='+',help='word:external=folder');a=p.parse_args();terms={};counts={}
    for spec in a.spec:
        w,f=spec.split('=');counts[w],terms[w]=collect(Path(f),w)
        print(w,counts[w],summarize({w:terms[w]})[w],flush=True)
    total=summarize(terms)
    (HERE/'dr_exact_results.json').write_text(json.dumps(dict(counts=counts,columns=['input order','output order','insertion','forest','deg1','deg2','epsilon','zeta2','log_m2','real','imag'],
            graph_sums={w:[[ *k,str(v[0]),str(v[1])] for k,v in sorted(t.items())] for w,t in terms.items()},
            totals={w:[[ *k,str(v[0]),str(v[1])] for k,v in sorted(t.items())] for w,t in total.items()}),indent=1)+'\n')
if __name__=='__main__':main()
