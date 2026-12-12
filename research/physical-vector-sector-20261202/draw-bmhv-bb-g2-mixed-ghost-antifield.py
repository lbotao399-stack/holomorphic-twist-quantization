#!/usr/bin/env python3
"""Draw the marked mixed ghost and minus gaugino antifield packet."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
plt.rcParams.update({"font.family":"DejaVu Serif","mathtext.fontset":"cm"})
fig,ax=plt.subplots(figsize=(11,6.3),facecolor="white")
fig.subplots_adjust(left=.13,right=.87,top=.82,bottom=.28)
ax.set(xlim=(-3.2,3.2),ylim=(-1.65,2.15),aspect="equal");ax.axis("off")
ink,blue,green,brick="#15263a","#314c77","#206355","#93392f"
A=(0,1.25); B=(-1.35,-.24); C=(1.35,-.24)
def wave(a,b):
    a,b=map(np.asarray,(a,b));d=b-a;t=np.linspace(0,1,260)
    n=np.array((-d[1],d[0]))/np.linalg.norm(d)
    ax.plot(*(a[:,None]+d[:,None]*t+n[:,None]*.045*np.sin(16*np.pi*t)),color=blue,lw=1.5)
wave(A,B)
ax.plot((A[0],C[0]),(A[1],C[1]),color=ink,lw=1.4)
ax.plot((B[0],C[0]),(B[1],C[1]),color=green,ls=(0,(3,2)),lw=1.4)
ax.annotate("",xy=(-.23,-.24),xytext=(.22,-.24),arrowprops=dict(arrowstyle="->",color=green,lw=1.3))
for u,v,col in ((B,(-2.32,-.88),green),(C,(2.32,-.88),brick)):
    ax.plot((u[0],v[0]),(u[1],v[1]),color=col,ls=(0,(3,2)),lw=1.4)
for u,col,r in ((A,brick,.078),(B,ink,.05),(C,ink,.05)):
    ax.add_patch(Circle(u,r,color=col,zorder=5))
ax.text(0,1.78,r'$\left.s_0\sum_A\left[-(\bar f_{++,A}+2it\lambda_A^{\ddagger-})/4\right]^2\right|_{\mathrm{evanescent,\ bilinear}}$',
        ha="center",fontsize=16,color=ink)
ax.text(-1.34,.47,r'$g\,c^\prime\partial^\mu[V_\mu,c]$',ha="right",fontsize=14,color=ink)
ax.text(1.34,.47,r'$g\,\lambda^\ddagger[\lambda,c]$',ha="left",fontsize=14,color=ink)
ax.text(.94,.80,"gluino",ha="left",fontsize=10,color=ink)
ax.text(0,-.54,"internal ghost",ha="center",fontsize=10,color=green)
ax.text(-2.30,-1.15,r'$c^1(p)$',ha="center",fontsize=16,color=green)
ax.text(2.30,-1.15,r'$\lambda^{\ddagger-,1}(q)$',ha="center",fontsize=16,color=brick)
fig.suptitle(r'Contracted $bb$: one rigid ghost, one exterior gauge ghost',y=.96,fontsize=21,color=ink,weight="bold")
fig.text(.5,.875,r'Majorana BMHV, $d=4-2\epsilon$; $t$ is the commuting rigid ghost.',ha="center",fontsize=12,color=ink)
fig.text(.5,.214,r'Marked triangle (both placements): $\frac{(p_0+ip_3)(q_1-iq_2)-(p_1-ip_2)(q_0+iq_3)}{12}$.',ha="center",fontsize=15,color=brick)
fig.text(.5,.156,r'$p=(1,0,2,0),\ q=(0,1,0,1)$ gives $-1/12$; ordinary Ward sum gives the same value.',ha="center",fontsize=13,color=ink)
fig.text(.5,.084,r'Literal source normalization; common $t g^2/(4\pi)^2$ omitted. The other three gluino-antifield components vanish.',ha="center",fontsize=10,color=ink)
fig.savefig(Path(__file__).parent/"out/bmhv-bb-g2-mixed-ghost-antifield.png",dpi=200)
