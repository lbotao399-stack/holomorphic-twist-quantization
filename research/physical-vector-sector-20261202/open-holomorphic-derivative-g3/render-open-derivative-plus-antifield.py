#!/usr/bin/env python3
"""Render the two ordered BMHV curvature-antifield triangle contributions."""
import argparse
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

p=argparse.ArgumentParser()
p.add_argument("output")
a=p.parse_args()
fig,ax=plt.subplots(figsize=(10.2,6.1),dpi=210)
fig.patch.set_facecolor("white")
ax.set_xlim(0,10.2); ax.set_ylim(0,6.1); ax.axis("off")
ink="#161821"; blue="#193d73"; serde="#44536a"
def wave(u,v,w=6):
    u=np.array(u);v=np.array(v);d=v-u;unit=d/np.linalg.norm(d)
    n=np.array([-unit[1],unit[0]])
    t=np.linspace(0,1,420); h=.058*np.sin(2*np.pi*w*t)*np.sin(np.pi*t)**.35
    y=u[:,None]+d[:,None]*t+n[:,None]*h
    ax.plot(*y,color=ink,lw=1.65)
def node(xy,c=ink):
    ax.scatter(*xy,s=23,c=c,zorder=3)
def txt(x,y,s,**kw):
    opts=dict(color=ink,fontsize=13,va="center",ha="center")
    opts.update(kw)
    ax.text(x,y,s,**opts)
txt(.35,5.75,"BMHV: the missing plus-gluino antifield",ha="left",fontsize=19,weight="bold",color=blue)
txt(.35,5.27,r"Input: $-\frac{1}{4}\,[\,(\nabla_{+\dot 1}\widehat f)_A\widehat f_B-\widehat f_A(\nabla_{+\dot 1}\widehat f)_B\,]$   with   $\widehat f=f_{++}+2it\lambda^{\ddagger-}$",ha="left",fontsize=13)
for i,x in enumerate((2.65,7.55)):
    s=(x,4.52); l=(x-1.0,2.93); r=(x+1.0,2.93)
    g,c=(l,r) if i==0 else (r,l)
    wave(s,l);wave(s,r);wave(l,r,7);wave(s,(x,4.96),2)
    wave(g,(g[0]+(-.59 if i==0 else .59),2.59),3)
    cx=c[0]; cy=c[1]
    dx=.73 if i==0 else -.73
    ax.plot([cx,cx+dx],[cy,cy-.40],ls=(0,(4,2)),lw=1.45,color=ink)
    for pt in (s,g,c):node(pt,blue if pt==s else ink)
    txt(x+.30,4.89,r"$V_\mu^{\,T_8}(p_2)$",ha="left",fontsize=11.5)
    txt(x-.22,4.55,"connection term",ha="right",fontsize=10.0,color=serde)
    txt(g[0]+(-.52 if i==0 else .52),3.47,"Yang–Mills\ncubic vertex",fontsize=10.5)
    txt(c[0]+(.46 if i==0 else -.46),3.46,r"$\lambda^{\ddagger+}(s_0\lambda_+)_{V^2}$",fontsize=10.7)
    txt(g[0]+(-.57 if i==0 else .57),2.43,r"$V_\mu^{\,T_1}(p_1)=p_{1\mu}$",fontsize=10.2)
    txt(cx+dx*.62,2.17,r"$\lambda^{\ddagger+}\ \longrightarrow\ \bar\lambda_{\dot1}^{\,T_2}(q)$",fontsize=10.0)
txt(5.1,1.78,r"Each orientation: $\mathrm{Res}_{1/\epsilon}=0,\qquad \mathrm{finite\ amplitude}=0.155958116+0.015613201\,i$",fontsize=11.2,color=blue)
ax.plot([.35,9.85],[1.47,1.47],lw=.85,color="#9caac0")
txt(.35,1.21,"Amplitudes at q = (1,0,2,0), after the linear Euler variation",ha="left",fontsize=11.5,weight="bold")
txt(.35,.87,r"$\mu^2=1$; rigid ghost $t$ and $g^3/(4\pi)^2$ stripped.   $(A,B)=(T_3,T_8)$.   Both loop orientations shown.",ha="left",fontsize=10.5)
txt(.35,.45,r"Four-node nonlocal contrast from this pair: $+0.328229539+0.325947866\,i$, canceling the previous residual.",ha="left",fontsize=10.5,color=blue)
plt.savefig(a.output,bbox_inches="tight",pad_inches=.13)
