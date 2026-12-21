"""Contract the component fan on the actual propagator columns of a fixed gauge."""
from functools import cache
from wick_join import Contractions
import manuscript_cubic as MC


def evaluator(md, vertices, edges, derivation):
    labels = {md.idx[m]:e for e in edges for m in (e,'-'+e)}
    join = Contractions(md.S, [labels.get(g//MC.NP) for g in range(md.S.n)]).join

    @cache
    def line(lab, key):
        E = edges[lab]
        if key is None:
            return E.laplacian(-1)
        DG = derivation(key,lab)
        return lambda p: MC.physical_propagator(md,E,DG,p)

    def amplitude(O,marked,key):
        F = O
        for j,vertex in enumerate(vertices):
            labs = [f'k{j}'] + ([f'r{j}'] if j else [])
            F = join(F,vertex,[(lab,line(lab,None if lab==marked else key)) for lab in labs])
            if not F:
                break
        return F
    return amplitude
