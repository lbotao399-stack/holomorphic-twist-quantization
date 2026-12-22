from pathlib import Path
import os,sys
os.chdir(Path(__file__).resolve().parents[2])
sys.path[:0]=['stage91']
from graded import *
from contacts import gaussian
from opened import shifts
from moments90 import simplex
for leg in (0,1):
 g=setup(leg,False)
 print('endpoint',leg,'tadpoles',expand(g.left['P']*g.roots.T.xreplace({x:-x for x in mu})).todok())
 for n,row in enumerate(tight(g,{'P':0},-1),1):
  for (a,b,tags,w),v in row.items():
   if a>=6 or b>=6: continue
   v=sign(labels[b],w,tags)*v
   print(labels[a]+labels[b],w,v,':',simplex(gaussian(v,n-1),shifts(n)))
