#!/usr/bin/env python3
"""Draw the actual ghost partners of the contracted pure gauge Ward row."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
plt.rcParams.update({"font.family":"DejaVu Serif","mathtext.fontset":"cm"})
fig, ax=plt.subplots(1,2,figsize=(12,6.5),facecolor="white")
fig.subplots_adjust(top=.81,bottom=.26,left=.05,right=.95,wspace=.30)
ink,blue,green,brick="#15263a","#314c77","#206355","#93392f"
def wave(axis,a,b):
    a,b=map(np.asarray,(a,b));w=b-a;t=np.linspace(0,1,260)
    n=np.array((-w[1],w[0]))/np.linalg.norm(w)
    axis.plot(*(a[:,None]+w[:,None]*t+n[:,None]*.045*np.sin(16*np.pi*t)),lw=1.4,color=blue)
for k,axis in enumerate(ax):
    C=(0,1.18);G=(-1.46,-.22);X=(1.46,-.22)
    axis.set(xlim=(-2.85,2.85),ylim=(-1.64,1.96),aspect="equal");axis.axis("off")
    wave(axis,C,G);wave(axis,C,X)
    axis.plot((G[0],X[0]),(G[1],X[1]),color=green,ls=(0,(3,2)),lw=1.4)
    axis.annotate("",xy=(.23,-.22),xytext=(-.21,-.22),arrowprops=dict(arrowstyle="->",color=green,lw=1.3))
    axis.plot((G[0],-2.22),(G[1],-.71),color=green,ls=(0,(3,2)),lw=1.4)
    axis.plot((X[0],2.22),(X[1],-.71),color=brick,ls=(0,(3,2)),lw=1.4)
    for v,co,size in [(C,brick,.075),(G,ink,.053),(X,ink,.053)]:
        axis.add_patch(Circle(v,size,color=co,zorder=5))
    axis.text(0,1.52,r'$\left.\sum_A(\bar f_{++,A})^2/16\right|_{V^2}$',ha="center",fontsize=17,color=ink)
    axis.text(-1.60,.52,r'$g\,c^\prime\partial^\mu[V_\mu,c]$',ha="right",fontsize=12,color=ink)
    axis.text(1.44,.49,(r'$g\,c^\prime\partial^\mu[V_\mu,c]$' if k==0
                         else r'$g\,V^{\ddagger\mu}[V_\mu,c]$'),ha="left",fontsize=12,color=ink)
    axis.text(-2.42,-.98,r'$c^1(p)$',ha="center",fontsize=15,color=green)
    axis.text(2.13,-.98,(r'$c^{\prime\,1}(q)\ \to\ -i q^\mu V_\mu^1(q)$' if k==0
                          else r'$V^{\ddagger\,1}(q)\ \to\ -q^2 V^1(q)$'),
              ha="center",fontsize=12,color=brick)
    axis.text(0,-.56,"internal ghost",ha="center",fontsize=10,color=green)
    axis.text(0,-1.48,(r"Antighost graph: triangle coefficient $i/8$" if k==0
                        else r"Vector-antifield graph: triangle coefficient $-1/4-i/32$"),
              ha="center",fontsize=13,color=ink)
fig.suptitle(r"Contracted $bb$: ordinary BMHV gauge-ghost Ward sum",fontsize=21,color=ink,weight="bold",y=.96)
fig.text(.5,.875,r'$p=(1,0,2,0)$, $q=(0,1,0,1)$, vector polarization $(1,1,0,1)$; exterior colors $1,1$.',
         ha="center",fontsize=12,color=ink)
fig.text(.5,.205,r'Ordinary two-vector family adds triangle coefficient $1/4-3i/32$. The three triangle coefficients sum to zero.',
         ha="center",fontsize=13,color=ink)
fig.text(.5,.147,r'After all logarithms cancel: barred sum $-1/48-i/32$, explicit hat sum $1/48+i/32$, full Ward amplitude $0$.',
         ha="center",fontsize=14,color=brick)
fig.text(.5,.082,r'Literal source normalization. Common $g^2/(4\pi)^2$ omitted; sewing signs include the exterior ghost to the left.',
         ha="center",fontsize=10,color=ink)
fig.savefig(Path(__file__).parent/"out/bmhv-bb-g2-ordinary-pure-gauge-ward.png",dpi=200)
