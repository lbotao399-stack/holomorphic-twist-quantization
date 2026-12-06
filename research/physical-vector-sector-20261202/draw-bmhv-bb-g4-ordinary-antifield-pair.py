#!/usr/bin/env python3
"""Render the actual vector-antifield/antighost Ward pair and its audited projection."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

d=Path(__file__).resolve().parent
plt.rcParams.update({"mathtext.fontset":"stix","font.family":"DejaVu Serif"})
fig=plt.figure(figsize=(12,8.1),dpi=200,facecolor="white")
ink="#182439";blue="#284b7d";green="#166359"
fig.text(.067,.943,"BMHV one-loop Ward pair at fourth coupling order",fontsize=19,color=ink)
fig.text(.068,.904,r"$b_A b^A$ in pure $\mathcal{N}=1$ SYM  |  One ordinary ring topology shown in each channel",fontsize=12,color="#526376")

def draw(rect,title,right=False):
    ax=fig.add_axes(rect); ax.set_xlim(-1.6,1.6);ax.set_ylim(-1.35,1.44);ax.set_aspect("equal");ax.axis("off")
    ax.text(0,1.39,title,ha="center",fontsize=13,color=blue)
    xy=np.array([(0,.74),(.76,.39),(.84,-.36),(0,-.82),(-.84,-.36),(-.76,.39)])
    def ln(a,b,kind="V",color=ink):
        u=b-a; rr=np.linalg.norm(u); v=np.array([-u[1],u[0]])/rr
        t=np.linspace(0,1,220)
        if kind=="V":
            cur=a+t[:,None]*u+.025*np.sin(2*np.pi*max(4,round(9*rr))*t)[:,None]*v
            ax.plot(*cur.T,lw=1.25,color=color)
        else:
            ax.plot([a[0],b[0]],[a[1],b[1]],lw=1.35,color=color,ls="--" if kind=="c" else "-")
            if kind=="c":
                a1=a+.36*u;a2=a+.56*u
                ax.annotate("",xy=a2,xytext=a1,arrowprops={"arrowstyle":"->","color":color,"lw":1.1})
    for i,f in enumerate(("V","V","V","c","L","V")):ln(xy[i],xy[(i+1)%6],f)
    ax.scatter(xy[1:,0],xy[1:,1],s=17,color=ink,zorder=3)
    ax.scatter(*xy[0],s=53,marker="s",color=green,zorder=3)
    ax.text(0,1.01,r"$\frac{1}{16}f_{++}^{A,\mathrm{lin}} f_{++,A}^{\mathrm{lin}}$",ha="center",fontsize=13,color=green)
    for j,end,label,kind in [(1,(1.25,.59),r"$V_\mu$","V"),(2,(1.32,-.58),r"$V_\mu$","V"),
                              (3,(0,-1.15),r"$c^{\prime a}(q)$" if right else r"$V_{\mu}^{\ddagger a}(q)$","c" if right else "L"),
                              (5,(-1.24,.55),r"$\bar\lambda_{\dot 1}$","L")]:
        ep=np.array(end)
        ln(xy[j],ep,kind,blue)
        ax.text(ep[0]+.07*np.sign(ep[0]),ep[1]-.07,label,
                ha="center" if j==3 else ("left" if ep[0]>0 else "right"),
                va="top" if j==3 else "bottom",fontsize=13,color=blue)
    ax.text(.12,.39,r"$-g f^{abc}(\partial_\mu V_\nu^a)V_\mu^bV_\nu^c$",ha="center",fontsize=10,color=ink)
    ax.text(.05,.13,r"$\frac{g}{2} f^{abc}\lambda^{aT}C\gamma^\mu V^b_\mu\lambda^c$",ha="center",fontsize=10,color=ink)
    ax.text(-.06,-.10,r"$c^\prime\partial_\mu (s_0V_\mu)_{\mathrm{rigid}}$",ha="center",fontsize=10,color=ink)
    ax.text(.14,-.44,
       r"$g f^{abc}c^{\prime a}\partial_\mu(V_\mu^b c^c)$" if right else
       r"$g f^{abc}V_\mu^b c^c V_\mu^{\ddagger a}$",ha="center",fontsize=10,color=ink)
draw([.057,.399,.445,.48],"Vector-antifield channel")
draw([.502,.399,.445,.48],"Antighost channel",True)
fig.lines.append(plt.Line2D([.067,.932],[.39,.39],transform=fig.transFigure,color="#cfd7e1",lw=1))
fig.text(.067,.344,r"Before sewing: antighost amplitude $= i q_\mu$ times vector-antifield amplitude.",fontsize=13,color=ink)
fig.text(.067,.301,r"After sewing: use $-q^2 V_\mu+q_\mu(q\cdot V)$; the longitudinal part cancels.",fontsize=13,color=green)
fig.text(.067,.235,r"All three sewn slots, colors $(1,1,2,2)$: $1/\epsilon$ residue $=0$; evanescent finite $=0$.",fontsize=12,color=ink)
fig.text(.067,.192,"Ordinary finite term: 25 scalar boxes and 21 scalar triangles, plus bubble logarithms and rational terms.",fontsize=11,color=ink)
fig.text(.067,.145,r"One box coefficient: $(-39638-136197i)/256$ in units of $g^4/(4\pi)^2$, rigid ghost stripped.",fontsize=11,color=ink)
fig.text(.067,.111,r"The box is labeled by six squared separations $(1,14,17,21,24,1)$ in the canonical order.",fontsize=10,color="#526376")
fig.text(.067,.059,"This is one Ward graph family at one projection, not the complete one-loop differential.",fontsize=10,color="#526376")
fig.savefig(d/"out/bmhv-bb-g4-ordinary-antifield-pair-all-slots.png")
