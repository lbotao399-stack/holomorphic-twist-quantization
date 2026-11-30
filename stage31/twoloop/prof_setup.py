import cProfile, pstats, time, sys
import sympy as sp
import graphs as GR, scan as SC
G, emb = GR.all_diagrams()[1]
pair = ("X0", "X1")
t0 = time.time()
pr = cProfile.Profile(); pr.enable()
gr = GR.Graph(G, emb, {pair[0]: SC.vec(*SC.KAP[0]), pair[1]: SC.vec(*SC.KAP[1])}, SC.vec(1, 0), SC.vec(0, 1), keys=("G0",))
pr.disable()
print("setup", time.time() - t0, flush=True)
pstats.Stats(pr).sort_stats("cumulative").print_stats(25)
