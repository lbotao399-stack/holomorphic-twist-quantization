import sys, time
t0=time.time()
sys.path.insert(0,__import__('os').path.join(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.dirname(__import__('os').path.abspath(__file__))), 'vendor'), 'step2', 'strict', 'action', 'engine_a', 'src.nosync'))
import sa_core as SA, sa_ob as SO, sa_fit as SF
print('import', time.time()-t0)
import numpy as np
E=SA.E
print(E.NS, SA.Q.NS, E.TYPES, list(E.OFS.items()))
rng=np.random.default_rng(3)
p=np.array([1,-1,2,0])
L=[SA.leg('c', np.array([1]), p), SA.leg('AV', E.BASIS['AV'][0].astype(complex)+2*E.BASIS['AV'][2], -p)]
t0=time.time()
r=SA.cycle_sum(L, [], what=('fin',('pole',1)))
print('cycle', time.time()-t0, SO.reduce_colour(r,2,'fin',0))
