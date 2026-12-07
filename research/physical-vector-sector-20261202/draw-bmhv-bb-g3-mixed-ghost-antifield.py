#!/usr/bin/env python3
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.family":"DejaVu Serif","mathtext.fontset":"cm"})
fig,axs=plt.subplots(2,2,figsize=(12,9),facecolor="white")
fig.subplots_adjust(left=.038,right=.962,top=.778,bottom=.131,wspace=.10,hspace=.29)
ink,blue,green,brick="#172847","#355b8c","#206355","#a04032"
def line(ax,a,b,style,color=None):
    a,b=map(np.asarray,(a,b))
    if style=="wave":
        t=np.linspace(0,1,300);d=b-a;n=np.array((-d[1],d[0]))/np.linalg.norm(d)
        ax.plot(*(a[:,None]+d[:,None]*t+n[:,None]*.031*np.sin(16*np.pi*t)),color=color or blue,lw=1.45)
    else:
        ax.plot((a[0],b[0]),(a[1],b[1]),color=color or (green if style=="dash" else ink),
                ls=(0,(4,3)) if style=="dash" else "-",lw=1.5)
names=[("Three-vector box","three-vector",r"$+(1+3i)/48$"),
       ("Cubic-source triangle","source",r"$+(1+3i)/24$"),
       ("Ghost box","ghost",r"$+(1+3i)/48$"),
       ("Gluino box","gluino",r"$-(1+3i)/24$")]
for ax,(title,kind,amp) in zip(axs.flat,names):
    ax.axis("off");ax.set(xlim=(-3.3,3.3),ylim=(-1.65,1.7),aspect="equal")
    a=(0,1.01);b=(-1.05,-.29);c=(1.05,-.29)
    x={"three-vector":(-1.09,.58),"ghost":(0,-.64),"gluino":(1.09,.58)}.get(kind)
    ax.text(0,1.52,title,ha="center",color=ink,fontsize=14,fontweight="bold")
    if kind=="three-vector":
        line(ax,a,x,"wave");line(ax,x,b,"wave");line(ax,x,(-1.61,.95),"wave")
        ax.text(-1.67,.91,r"$V^3(r)$",ha="right",color=blue,fontsize=12)
        ax.text(-1.23,.48,r"$g\langle\partial_\mu V_\nu,[V_\mu,V_\nu]\rangle$",ha="right",fontsize=9)
    else:line(ax,a,b,"wave")
    if kind=="gluino":
        line(ax,a,x,"solid");line(ax,x,c,"solid");line(ax,x,(1.61,.95),"wave")
        ax.text(1.67,.91,r"$V^3(r)$",ha="left",color=blue,fontsize=12)
        ax.text(1.22,.45,r"$g\langle\bar\lambda,\gamma^\mu[V_\mu,\lambda]\rangle$",ha="left",fontsize=9)
    else:line(ax,a,c,"solid")
    if kind=="ghost":
        line(ax,b,x,"dash");line(ax,x,c,"dash");line(ax,x,(0,-1.05),"wave")
        ax.text(.12,-1.09,r"$V^3(r)$",ha="left",color=blue,fontsize=12)
        ax.text(-.14,-.98,r"$g\langle c',\partial^\mu[V_\mu,c]\rangle$",ha="right",fontsize=9)
    else:line(ax,b,c,"dash")
    if kind=="source":
        line(ax,a,(.70,1.11),"wave")
        ax.text(.77,1.10,r"$V^3(r)$",ha="left",color=blue,fontsize=12)
    line(ax,b,(-1.63,-.70),"dash");line(ax,c,(1.63,-.70),"dash",brick)
    ax.text(-1.70,-.76,r"$c^1(p)$",ha="right",color=green,fontsize=13)
    ax.text(1.70,-.76,r"$\lambda^{\ddagger-,2}(q)$",ha="left",color=brick,fontsize=13)
    ax.text(-1.20,-.25,r"$g\langle c',\partial^\mu[V_\mu,c]\rangle$",ha="right",fontsize=9)
    ax.text(1.20,-.25,r"$g\langle\lambda^\ddagger,[\lambda,c]\rangle$",ha="left",fontsize=9)
    ax.scatter(*a,s=46,color=brick,zorder=5)
    for w in (b,c,x):
        if w is not None:ax.scatter(*w,s=24,color=ink,zorder=5)
    ax.text(0,-1.48,amp,ha="center",color=brick,fontsize=16)
fig.text(.5,.95,r"Contracted $bb$ at $g^3$: ghost, gluino antifield, vector",ha="center",color=ink,fontsize=21,fontweight="bold")
fig.text(.5,.905,r"Majorana BMHV, $d=4-2\epsilon$; $t$ is the commuting rigid ghost.",ha="center",fontsize=12,color=ink)
fig.text(.5,.859,r"Red insertion: evanescent part of $s_0\sum_A[-(\bar f_{++,A}+2it\lambda_A^{\ddagger-})/4]^2$",ha="center",fontsize=14,color=brick)
fig.text(.5,.817,r"$p=(0,1,2,0),\ q=(0,1,0,1),\ r=(2,-1,1,2)$; vector polarization $(1,1,1,1)$",ha="center",fontsize=12,color=ink)
fig.text(.5,.091,r"Independent ordinary Ward sum $=$ marked sum $=\ (1+3i)/24$.",ha="center",fontsize=17,color=ink)
fig.text(.5,.053,r"Coefficients multiply $t g^3/(4\pi)^2$. Poles, boxes, triangles, and scale logs vanish in the ordinary sum.",ha="center",fontsize=10.6,color=ink)
fig.savefig(Path(__file__).parent/"out/bmhv-bb-g3-mixed-ghost-antifield.png",dpi=205)
