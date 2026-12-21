"""The two full component propagators and the physical marked Laplacian."""
from functools import cache
import sys
from pathlib import Path
from gaussian import Table


def install(QP):
    from wick_join import Contractions
    MK,MC = QP.MK,QP.MC
    original = MK.triangle
    vertex = QP.PairModes.vertex
    by_trace = {}

    def cubic(self,triple):
        cols = tuple(self.colour[m] for m in triple)
        def traced(x,y,z):
            return x[1]==y[0] and y[1]==z[0] and z[1]==x[0]
        key = (tuple(triple), traced(*cols), traced(*cols[::-1]))
        if not any(key[1:]):
            return {}
        if key not in by_trace:
            by_trace[key] = vertex(self,triple)
        return by_trace[key]
    QP.PairModes.vertex = cubic
    store = {}
    old_lift = QP.PairModes.lifted
    old_project = QP.projector
    md = QP.PairModes()
    projection = old_project(md)
    QP.projector = lambda other: projection
    QP.MK.IntegralTable = Table

    def lifted(self,data,key,modes):
        if data is not QP.DATA:
            return old_lift(self,data,key,modes)
        name = (key,tuple(modes))
        if name not in store:
            store[name] = old_lift(self,data,key,modes)
        return store[name]
    QP.PairModes.lifted = lifted
    labels = {md.idx[m]:i for i in (1,2,3) for m in (f'k{i}',f'-k{i}')}
    op = Contractions(md.S,[labels.get(g//MC.NP) for g in range(md.S.n)])

    @cache
    def heat(i):
        return MC.edge_space(md,i).laplacian(-1)

    @cache
    def prop(key,i):
        E = MC.edge_space(md,i)
        DG = md.S.derivation(lifted(md,QP.DATA,key,[f'k{i}',f'-k{i}'])[0],1)
        return lambda pair: MC.physical_propagator(md,E,DG,pair)

    def triangle(self,edges,DG,O,I1,I2):
        if not I1 or not I2:
            return {m:{} for m in (1,2,3)}
        key = DG["gauge"]
        T1P = op.join(O,I1,[(1,prop(key,1))])
        T1K = op.join(O,I1,[(1,heat(1))])
        return {1:op.join(T1K,I2,[(3,prop(key,3)),(2,prop(key,2))]),
                2:op.join(T1P,I2,[(3,prop(key,3)),(2,heat(2))]),
                3:op.join(T1P,I2,[(3,heat(3)),(2,prop(key,2))])}
    MK.triangle = triangle
    return original


if __name__=="__main__":
    import json,time
    ROOT = Path(__file__).resolve().parents[1]
    sys.path.insert(0,str(ROOT/"stage24"))
    import q1_pairs as QP
    import q1_density as QD
    from history import compare
    from q1_transport import analyse
    install(QP)
    mode,x,y,*dots=sys.argv[1:]
    pattern = (list(dots)+['',''])[:2]
    target = f'{mode}_{x}{pattern[0]}_{y}{pattern[1]}.json'
    start = time.time()
    r = (QD.run if mode=='dens' else QP.run)(x,y,*pattern)
    print('raw seconds',r['seconds'],flush=True)
    copy = ROOT.parent / target
    copy.write_text(json.dumps(r,indent=1))
    if mode=='q1':
        analyse(copy)
    print('full seconds',time.time()-start,flush=True)
    print(compare(ROOT/'stage24'/'out'/target,copy))
