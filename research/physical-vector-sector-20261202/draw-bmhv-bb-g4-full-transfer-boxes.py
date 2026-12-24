#!/usr/bin/env python3
"""Illustrate the verified ordinary g4 full-transfer box cancellation."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
d=Path(__file__).resolve().parent
plt.rcParams.update({"mathtext.fontset":"stix","font.family":"DejaVu Serif"})
ink="#17243b"; blue="#28507f"; green="#156b5b"; soft="#526477"
fig=plt.figure(figsize=(12.5,8.4),dpi=210,facecolor="white")
fig.text(.065,.946,r"BMHV at $g^4$: all 18 full-transfer box coefficients cancel",fontsize=20,color=ink)
fig.text(.065,.905,r"Contracted $b_A b^A$  |  pure $\mathcal{N}=1$ SYM  |  fixed rank-three projection and colors $(1,1,2,2)$",fontsize=12,color=soft)

def make(rect,title):
    ax=fig.add_axes(rect);ax.set_xlim(-1.82,1.88);ax.set_ylim(-1.12,1.56);ax.set_aspect("equal");ax.axis("off")
    ax.text(0,1.49,title,ha="center",fontsize=12.5,color=blue)
    return ax

def line(ax,a,b,mode="V",color=ink):
    a,b=np.array(a),np.array(b)
    v=b-a;n=np.array([-v[1],v[0]])/np.linalg.norm(v)
    t=np.linspace(0,1,270)
    q=a+t[:,None]*v
    if mode=="V":q+=.025*np.sin(2*np.pi*max(5,round(9*np.linalg.norm(v)))*t)[:,None]*n
    ax.plot(*q.T,color=color,lw=1.38,ls="--" if mode=="D" else "-")

def ring(ax,xy):
    for i in range(len(xy)):line(ax,xy[i],xy[(i+1)%len(xy)])
    ax.scatter(xy[1:,0],xy[1:,1],s=20,color=ink,zorder=4)
    ax.scatter(*xy[0],s=70,marker="s",color=green,zorder=4)
    ax.text(0,1.1,r"$\frac{1}{16}f_{++}^{A,\mathrm{lin}}f_{++,A}^{\mathrm{lin}}$",fontsize=15,ha="center",color=green)

ax=make([.055,.43,.43,.43],"Example upper ring: four ordinary cubic vertices")
xy=np.array([(0,.8),(.79,.34),(.55,-.50),(-.55,-.50),(-.79,.34)])
ring(ax,xy)
for j,e,tag in [(1,(1.29,.58),r"$s_0 V_\mu|_{\bar\lambda}$"),(2,(.94,-.91),r"$V_\mu$"),
                 (3,(-.94,-.91),r"$V_\mu$"),(4,(-1.29,.58),r"$V_\mu$")]:
    line(ax,xy[j],e,color=blue)
    ax.text(e[0]+.06*np.sign(e[0]),e[1],tag,ha="left" if e[0]>0 else "right",va="center",fontsize=12.5,color=blue)
ax.text(0,.03,r"$-g f^{abc}(\partial_\mu V_\nu^a)V_\mu^bV_\nu^c$",ha="center",fontsize=12,color=ink)
ax.text(0,-.28,"Five routes reduced to boxes",fontsize=8.8,ha="center",color=soft)
ax=make([.512,.43,.43,.43],"Example lower ring: one nonlinear sewing")
xy=np.array([(0,.80),(.76,.18),(0,-.52),(-.76,.18)])
ring(ax,xy)
for j,e in [(1,(1.32,.51)),(3,(-1.32,.51))]:
    line(ax,xy[j],e,color=blue)
    ax.text(e[0]+.06*np.sign(e[0]),e[1],r"$V_\mu$",ha="left" if e[0]>0 else "right",va="center",fontsize=12.5,color=blue)
join=(0,-.79)
line(ax,xy[2],join,"D",blue)
ax.scatter(*join,s=19,color=blue)
line(ax,join,(.52,-1.07),"V",blue)
line(ax,join,(-.52,-1.07),"L",blue)
ax.text(.63,-1.02,r"$V_\mu$",fontsize=12,color=blue)
ax.text(-.63,-1.02,r"$\bar\lambda$",ha="right",fontsize=12,color=blue)
ax.text(0,.34,r"$-g f^{abc}(\partial_\mu V_\nu^a)V_\mu^bV_\nu^c$",ha="center",fontsize=10.4,color=ink)
ax.text(0,.08,r"$\lambda^\ddagger$ coupled to",ha="center",fontsize=8.5,color=ink)
ax.text(0,-.02,"quadratic rigid curvature",ha="center",fontsize=8.2,color=ink)
ax.text(.20,-.59,r"$g f^{abc}V_\mu^b(C\gamma^\mu\bar\lambda)^c$",ha="left",fontsize=10.3,color=blue)
fig.lines.append(plt.Line2D([.065,.934],[.417,.417],transform=fig.transFigure,color="#d7dee8",lw=1))
fig.text(.065,.374,r"Six boxes: the lower sewing vanishes by color; the upper graphs sum to zero.",fontsize=13,color=green)
fig.text(.065,.330,r"Example $(1,14,22,21,29,2)$: $(-299728-52778i+351383+43445i-51655+9333i)/512=0$.",fontsize=11.2,color=ink)
fig.text(.065,.284,r"Terms shown in order: earlier two families, pure-vector family, rigid plus-antifield family.",fontsize=9.5,color=soft)
fig.text(.065,.225,r"Twelve boxes: the independently computed lower term cancels the upper coefficient.",fontsize=13,color=green)
fig.text(.065,.181,r"Example $(1,14,24,19,29,2)$: $(-5621+7303i)/64+(5621-7303i)/64=0$.",fontsize=11.2,color=ink)
fig.text(.065,.125,r"Coefficients are for literal $bb$, in units of $g^4/(4\pi)^2$ with the rigid ghost stripped.",fontsize=10.2,color=ink)
fig.text(.065,.078,"The remaining endpoint boxes, triangles, logarithms and local terms are not included.",fontsize=10.2,color=soft)
fig.savefig(d/"out/bmhv-bb-g4-full-transfer-boxes.png")
