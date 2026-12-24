"""Recover the Wick half-edges contributing to each of the 23 colour sums."""
from collections import defaultdict
from pathlib import Path
import json,sys
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'stage36/ch3_1_4'))
import g3run as gr
import cring

class Incidence(cring.CRingT):
    def evaluate(self,terms,legs,lines,assign,ext,_):
        results=defaultdict(lambda:defaultdict(dict))
        super().evaluate(terms,legs,lines,assign,ext,results)
        components=[]
        for ck,d in results.items():
            for ee,dd in d.items():
                if 1 not in dd:continue
                a=np.asarray(dd[1])
                expr=gr.bps3((-2*a).reshape(-1),a.shape,ext,ee)
                if expr!=0:components.append([ck,str(gr.AN.sp.expand(expr))])
        if components:
            def name(h):
                s=terms[h[0]].slots[h[1]]
                return cring.fkey(s)+('h' if s.hat else '')
            self.rows.append(dict(terms=[t.name for t in terms],edges=[[a,b,name(a),name(b)] for a,b in lines],
                  external=[[h,k,name(h)] for h,k in assign.items()],amplitudes=components))

def main():
    V=gr.MJ.build(hat_gluon=False,with_w=True,keep_ds=(3,))
    V["verts"].append(gr.B.Vertex("4g",[gr.MM.retag(t) for t in gr.mext.four_gluon().terms],2))
    ds,db=gr.MJ.insertion_vertices(V,hat_gluon=False)
    vs={v.name:v for v in [*V["verts"],*ds,*db]};E,O,_=gr.letters("O1")
    ext=[("SbP",0,"C"),("L",1,"D"),("V",2,"E")]
    ring=Incidence(gr.MD.Model,gr.B.Engine(n_ext=3,emax=0)); rep={}
    for seq in json.loads((HERE/'mixed_ring_input.json').read_text())['3']:
        kind,chain=seq.split(':');ring.rows=[]
        ring.run(E if kind=='E' else O,[vs[n] for n in chain.split('>')],ext,order=3)
        rep[seq]=ring.rows
    (HERE/'mixed_incidence.json').write_text(json.dumps(rep,separators=(',',':'))+'\n')
    print(len(rep),sum(map(len,rep.values())))
if __name__=='__main__':main()
