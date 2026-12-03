"""Coincident two-site contractions involving a curvature half-edge."""
from pathlib import Path
import sys,json
import sympy as s
import marked_fan as fan
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'stage35/ch06_explicit'))
import covd_pairs as cp
HERE=Path(__file__).resolve().parent

def main():
    md=cp.LoopModes({'k':(0,)*4},{'p1':(0,)*4,'p2':(0,)*4},{'k':(0,1),'p1':(0,1),'p2':(1,0)})
    E=md.edge('k');L=[]
    def factor(f,m):
        if f in ('V1','V2'):
            return {(md.idx[m]*cp.NP+i,):cp.Exact.const(c) for i,c in enumerate(cp.SPLUS[int(f[1])-1]) if c}
        return md.letter(f,m,'')
    fs=['V1','V2','c','b','g','be']
    for seg in [1,2]:
        keys=fan.ML.install(seg,fan.SM.T,'source_edge_');d,r,m=[fan.ML.derivation(md,x,'k',i) for x,i in zip(keys,(1,1,0))]
        kernels={'P':fan.ML.op_P(md,E,d),'K':fan.ML.op_cut(md,E),'M':fan.ML.op_Pprime(md,E,m),'R':fan.ML.op_P(md,E,r)}
        for f in fs:
            for h in fs:
                if 'V' not in f+h:continue
                row=md.S.mul(factor(f,'k'),factor(h,'-k'))
                for label,k in kernels.items():
                    v=k(row);L.append([seg,f,h,label,str(v[()].sym()) if () in v else '0'])
    (HERE/'source_edges.json').write_text(json.dumps(L,separators=(',',':'))+'\n')
    print('source self contractions',len(L),'nonzero',[(a,b,c,d,e) for a,b,c,d,e in L if e!='0'],flush=True)
if __name__=='__main__':main()
