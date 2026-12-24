#!/usr/bin/env python3
"""Illustrate the rank-four Ward replay only after the exact audit passes."""
from pathlib import Path
import json
import sympy as S
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
d=Path(__file__).resolve().parent
plt.rcParams.update({"mathtext.fontset":"stix","font.family":"DejaVu Serif"})
F=plt.figure(figsize=(13,8.9),facecolor="white",dpi=205)
ink="#19283e";teal="#176c5e";blue="#2c527d";muted="#596d85"
report=json.loads((d/"out/rank-four-separated/ward-summary.json").read_text())
assert report["ordinary_complete"] and report["matches_independent_marked"]
assert report["geometry"]["determinant"]==-4
F.text(.063,.961,r"BMHV one-loop $bb$: rank-four $g^4$ Ward check",fontsize=21,color=ink)
F.text(.063,.921,r"Pure $\mathcal{N}=1$ SYM  |  fixed $\bar\lambda_{\dot 1} V V V$ projection, colors $(1,1,2,2)$",fontsize=12,color=muted)
F.text(.063,.877,r"$b_A=-\frac{1}{4}(\kappa_{AB}\bar f^B_{++}+2i\lambda_A^{\ddagger-})$",fontsize=12.5,color=muted)

def axbox(rect,title):
    ax=F.add_axes(rect); ax.set_xlim(-1.86,1.86); ax.set_ylim(-1.36,1.53); ax.axis("off"); ax.set_aspect("equal")
    ax.text(0,1.42,title,ha="center",fontsize=11,color=blue)
    return ax

def line(ax,a,b,style="V",color=ink):
    a,b=np.array(a),np.array(b); dr=b-a
    t=np.linspace(0,1,180)
    v=a+t[:,None]*dr
    if style=="V":
        n=np.array([-dr[1],dr[0]])/np.linalg.norm(dr)
        v+=.029*np.sin(2*np.pi*max(4,round(8*np.linalg.norm(dr)))*t)[:,None]*n
    ax.plot(*v.T,color=color,lw=1.35,ls="--" if style in ("BV","c") else "-")

def ring(ax,p,styles,src=True):
    for i,u in enumerate(p):line(ax,u,p[(i+1)%len(p)],styles[i])
    ax.scatter(p[:,0],p[:,1],color=ink,s=18,zorder=4)
    if src:
        ax.scatter(*p[0],marker="s",color=teal,s=59,zorder=5)
        ax.text(0,1.12,r"$\frac{1}{16}f_{++}^{A,\mathrm{lin}}f_{++,A}^{\mathrm{lin}}$",ha="center",fontsize=13,color=teal)

def leg(ax,a,b,t="",typ="V",dx=0,dy=0,align="center"):
    line(ax,a,b,typ,blue)
    if t:ax.text(b[0]+dx,b[1]+dy,t,fontsize=11.7,color=blue,ha=align,va="center")

x=axbox([.05,.46,.3,.405],"Upper source: four cubic vector vertices")
p=np.array([(0,.76),(.78,.28),(.53,-.51),(-.53,-.51),(-.78,.28)])
ring(x,p,("V",)*5)
leg(x,p[1],(1.23,.51),r"$(s_0V_\mu)_{\bar\lambda}$",dx=.05,align="left")
leg(x,p[2],(.88,-.96),r"$V_\mu$",dx=.10)
leg(x,p[3],(-.88,-.96),r"$V_\mu$",dx=-.1)
leg(x,p[4],(-1.23,.51),r"$V_\mu$",dx=-.06,align="right")
x.text(0,.02,r"$-g f^{abc}(\partial_\mu V_\nu^a)V_\mu^b V_\nu^c$",ha="center",fontsize=9.5,color=ink)

x=axbox([.35,.46,.3,.405],"Upper source partner: minus antifield")
p=np.array([(0,.52),(.68,.08),(0,-.65),(-.68,.08)])
ring(x,p,("V",)*4,False)
x.scatter(*p[0],marker="s",color=teal,s=59,zorder=5)
line(x,p[0],(0,1.02),"BV",blue)
x.text(.03,1.17,r"$(s_0\lambda^{\ddagger-})_{\bar\lambda_{\dot1}}$",fontsize=11,color=blue,ha="center")
x.text(.24,.72,r"$\frac{i}{4}\lambda_A^{\ddagger-}(\kappa_{AB}\bar f_{++}^B)_{V^2}$",fontsize=10.8,color=teal)
leg(x,p[1],(1.28,.30),r"$V_\mu$",dx=.18)
leg(x,p[2],(0,-1.07),r"$V_\nu$",dy=-.17)
leg(x,p[3],(-1.28,.30),r"$V_\rho$",dx=-.18)
x.text(0,-.14,r"$-gf^{abc}(\partial_\mu V_\nu^a)V_\mu^bV_\nu^c$",ha="center",fontsize=8.65,color=ink)

x=axbox([.65,.46,.3,.405],"Bulk sewing: one tree spectator")
p=np.array([(-.52,.34),(.52,.34),(.52,-.61),(-.52,-.61)])
ring(x,p,("L","V","V","V"),False)
line(x,p[0],(-.53,.88),"BV",teal)
x.scatter(-.53,.88,marker="s",s=54,color=teal,zorder=5)
x.text(-.33,1.02,r"$\frac{i}{4}f_{++}^{A,\mathrm{lin}}\lambda_A^{\ddagger-}$",fontsize=11.8,color=teal)
leg(x,(-.53,.88),(-1.14,1.07),r"$V_\mu$",dx=-.15)
leg(x,p[1],(1.07,.65),r"$\bar\lambda_{\dot1}$","L",dx=.21)
leg(x,p[2],(1.04,-.92),r"$V_\mu$",dx=.13)
leg(x,p[3],(-1.04,-.92),r"$V_\nu$",dx=-.13)
x.text(0,.13,r"$\frac{g}{2}f^{abc}\lambda^{aT}C\gamma^\mu V^b_\mu\lambda^c$",ha="center",fontsize=8.65,color=ink)
x.text(0,-.34,r"$-gf^{abc}(\partial_\mu V_\nu^a)V_\mu^b V_\nu^c$",ha="center",fontsize=8.5,color=ink)

F.lines.append(plt.Line2D([.064,.935],[.442,.442],transform=F.transFigure,color="#d6dfe8",lw=1))
F.text(.064,.397,r"Rank four, both gluino Euler components active: $(i,-2i)$.",fontsize=13.2,color=teal)
F.text(.064,.349,r"All 30 box keys, 25 triangle keys, and all subset logarithms cancel separately.",fontsize=12.3,color=ink)
parts=report["ordinary_families"]
poles=[-S.sympify(parts[k]["pole"])/4 for k in ("upper","lower","lower_valence_bulk")]
assert sum(poles)==0 and S.sympify(parts["four_field_bulk"]["pole"])==0
a=-sum(S.sympify(v["barred_finite"]) for v in parts.values())/4
h=-sum(S.sympify(v["hat_finite"]) for v in parts.values())/4
fmt=lambda z:S.latex(S.expand(z))
F.text(.064,.294,rf"$1/\epsilon$ residues: upper $({fmt(poles[0])})$ + lower $({fmt(poles[1])})$ + bulk $({fmt(poles[2])})$ = 0.",fontsize=12.3,color=ink)
F.text(.064,.24,rf"Finite: barred $({fmt(a)})$ + explicit evanescent $({fmt(h)})$ = $3/2$, matching the independent marked sum.",fontsize=12.5,color=teal)
F.text(.064,.165,r"Literal $bb$ coefficients in $g^4/(4\pi)^2$, with the rigid ghost stripped.",fontsize=11,color=muted)
F.text(.064,.104,"One fixed four-field projection. General kinematics and other BV components remain open.",fontsize=10.4,color=muted)
F.savefig(d/"out/bmhv-bb-g4-ordinary-rank-four-separated.png")
