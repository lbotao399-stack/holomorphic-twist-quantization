#!/usr/bin/env python3
"""Draw the ordinary four-cubic vector pentagon and its computed coefficients."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
d=Path(__file__).resolve().parent

plt.rcParams.update({"mathtext.fontset":"stix","font.family":"serif","font.serif":["DejaVu Serif"]})
fig=plt.figure(figsize=(10.5,8.1),facecolor="white",dpi=210)
fig.text(.075,.939,"BMHV: the ordinary four-cubic vector pentagon",fontsize=20,color="#171c25")
fig.text(.076,.899,r"Contracted $b_A b^A$, pure $\mathcal{N}=1$ SYM, one loop",fontsize=13,color="#4a5365")
ax=fig.add_axes([.07,.38,.86,.5]); ax.set_xlim(-1.8,1.8);ax.set_ylim(-1.55,1.3);ax.set_aspect("equal");ax.axis("off")
A=np.array([(0,.65),(.79,.15),(.56,-.66),(-.56,-.66),(-.79,.15)])
ink="#293244";green="#1d675d";blue="#204a7c"

def wave(a,b,n=10,am=.032,color=ink):
    v=b-a;nrm=np.array([-v[1],v[0]])/np.linalg.norm(v)
    t=np.linspace(0,1,360)
    p=a+t[:,None]*v+am*np.sin(2*np.pi*n*t)[:,None]*nrm
    ax.plot(*p.T,color=color,lw=1.45,solid_capstyle="round")
for a,b in zip(A,np.roll(A,-1,axis=0)):wave(a,b)
ax.scatter(A[1:,0],A[1:,1],s=23,c=ink,zorder=4)
ax.scatter(*A[0],s=112,marker="s",c=green,zorder=4)
ax.text(0,.92,r"$\frac{1}{16}\,f_{++}^{A,\mathrm{lin}} f_{++,A}^{\mathrm{lin}}$",ha="center",fontsize=17,color=green)
ax.text(0,1.18,"Two linear curvature insertions",ha="center",fontsize=11,color=green)
targets=np.array([(1.37,.43),(.91,-1.22),(-.91,-1.22),(-1.37,.43)])
for a,b in zip(A[1:],targets):wave(a,b,n=6,color=blue)
ax.text(1.45,.47,r"$s_0 V_\mu|_{\bar\lambda_{\dot 1}}$",color=blue,fontsize=14,ha="left")
ax.text(.96,-1.26,r"$V_\mu$",color=blue,fontsize=14,ha="left",va="center")
ax.text(-.96,-1.26,r"$V_\mu$",color=blue,fontsize=14,ha="right",va="center")
ax.text(-1.44,.47,r"$V_\mu$",color=blue,fontsize=14,ha="right")
ax.text(0,-.06,"Four ordinary cubic vertices",ha="center",fontsize=9,color=ink)
ax.text(0,-.29,r"$-g f^{abc}(\partial_\mu V_\nu^a)V_\mu^b V_\nu^c$",ha="center",fontsize=12,color=ink)
ax.text(0,-1.48,r"Five internal $V_\mu$ propagators; extra-dimensional components retained",ha="center",fontsize=11,color=ink)
fig.lines.append(plt.Line2D([.075,.925],[.38,.38],transform=fig.transFigure,color="#dbdfe6",lw=1))
fig.text(.075,.344,r"Projection $\bar\lambda_{\dot 1},V,V,V$  •  units: $g^4/(4\pi)^2$ (rigid ghost stripped)",fontsize=13,color=ink)
fig.text(.075,.308,"External colors",fontsize=11,color=ink,weight="bold")
fig.text(.41,.308,r"Barred $1/\epsilon$ residue",fontsize=11,color=ink,weight="bold")
fig.text(.7,.308,"Evanescent finite",fontsize=11,color=ink,weight="bold")
for i,(cc,p,h) in enumerate([("(1,1,2,2)","11/12","-11/48"),("(1,2,1,2)","-11/24","11/96"),("(1,2,2,1)","-11/24","11/96")]):
    y=.269-i*.041
    fig.text(.075,y,"$"+cc+"$",fontsize=12,color=ink)
    fig.text(.43,y,"$"+p+"$",fontsize=12,color=ink)
    fig.text(.73,y,"$"+h+"$",fontsize=12,color=ink)
fig.text(.075,.114,r"Evanescent finite $=-\frac{1}{4}$ × barred pole residue for this graph family.",fontsize=12,color=green)
fig.text(.075,.076,"The barred finite part has 26 box and 24 triangle masters per color probe.",fontsize=10,color="#4a5365")
fig.text(.075,.050,r"Open: their cancellation against the other graphs and counterterms in $s_1(bb)$.",fontsize=10,color="#4a5365")
fig.savefig(d/"out/bmhv-bb-g4-ordinary-vector-pentagon.png")
