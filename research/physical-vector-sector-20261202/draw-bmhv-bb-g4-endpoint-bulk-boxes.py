#!/usr/bin/env python3
"""Render two actual ordinary bulk sewings and an exact endpoint cancellation."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
d=Path(__file__).resolve().parent
plt.rcParams.update({"mathtext.fontset":"stix","font.family":"DejaVu Serif"})
fig=plt.figure(figsize=(12.5,8.8),facecolor="white",dpi=210)
ink="#16243a"; blue="#285078"; green="#166555"; soft="#597084"
fig.text(.063,.942,r"BMHV at $g^4$: all 28 scalar box coefficients cancel",fontsize=21,color=ink)
fig.text(.064,.905,r"Contracted $b_A b^A$  |  pure $\mathcal{N}=1$ SYM  |  fixed rank-three projection, colors $(1,1,2,2)$",fontsize=11.7,color=soft)

def line(ax,a,b,style="V",c=ink):
    a,b=np.array(a),np.array(b)
    v=b-a
    t=np.linspace(0,1,240)
    q=a+t[:,None]*v
    if style=="V":
        norm=np.array([-v[1],v[0]])/np.linalg.norm(v)
        q+=.025*np.sin(2*np.pi*max(4,round(8.6*np.linalg.norm(v)))*t)[:,None]*norm
    ax.plot(*q.T,color=c,lw=1.3,ls="--" if style in ("c","BV") else "-")

def axes(rect,title):
    a=fig.add_axes(rect);a.set_xlim(-1.8,1.8);a.set_ylim(-1.39,1.43);a.set_aspect("equal");a.axis("off")
    a.text(0,1.32,title,ha="center",fontsize=12.5,color=blue)
    return a

def loop(a,xy,sty):
    for j,typ in enumerate(sty):line(a,xy[j],xy[(j+1)%len(xy)],typ)
    a.scatter(xy[:,0],xy[:,1],c=ink,s=21,zorder=4)

def leg(a,s,t,label,sty="V",dx=0,dy=0,halign="center"):
    line(a,s,t,sty,blue)
    a.text(t[0]+dx,t[1]+dy,label,ha=halign,va="center",fontsize=12,color=blue)

def source(a,x,y,label):
    a.scatter(x,y,marker="s",s=61,color=green,zorder=4)
    leg(a,(x,y),(x-.52,y+.20),r"$V_{\mathrm{spectator}}$",dx=-.07,dy=.03,halign="right")
    a.text(x+.095,y+.09,label,ha="left",fontsize=11.5,color=green)

# Euler: two gluino-vector vertices and two cubic gauge vertices.
a=axes([.06,.446,.43,.43],"Example Euler bulk ring")
v=np.array([(-.56,.38),(.57,.38),(.57,-.62),(-.56,-.62)])
loop(a,v,("L","V","V","V"))
source(a,-.55,.91,r"$\frac{i}{4}f_{++}^{A,\mathrm{lin}}\lambda_A^{\ddagger-}$")
line(a,(-.55,.91),v[0],"BV",green)
a.text(-.68,.62,"BV sewing",va="center",ha="right",fontsize=8,color=green)
leg(a,v[1],(1.11,.62),r"$\bar\lambda_{\dot1}$","L",dx=.07,halign="left")
leg(a,v[2],(1.13,-.91),r"$V_\mu$",dx=.07,halign="left")
leg(a,v[3],(-1.13,-.91),r"$V_\mu$",dx=-.07,halign="right")
a.text(0,.13,r"$\frac{g}{2} f^{abc}\lambda^{aT}C\gamma^\mu V^b_\mu\lambda^c$",ha="center",fontsize=11,color=ink)
a.text(0,-.33,r"$-g f^{abc}(\partial_\mu V_\nu^a)V_\mu^bV_\nu^c$",ha="center",fontsize=11,color=ink)

# Rigid: antifield vertex, shift mixing, gluino-vector vertex,
# and two cubic gauge vertices.
a=axes([.51,.446,.43,.43],"Example rigid bulk ring")
v=np.array([(-.57,.47),(.35,.46),(.81,-.15),(.35,-.77),(-.63,-.57)])
loop(a,v,("c","L","V","V","V"))
source(a,-.57,.96,r"$\frac{1}{16}f_{++}^{A,\mathrm{lin}}f_{++,A}^{\mathrm{lin}}$")
line(a,(-.57,.96),v[0],"BV",green)
a.text(-.72,.65,"BV sewing",va="center",ha="right",fontsize=8,color=green)
leg(a,v[2],(1.30,.15),r"$\bar\lambda_{\dot1}$","L",dx=.07,halign="left")
leg(a,v[3],(.91,-1.13),r"$V_\mu$",dx=.07,halign="left")
leg(a,v[4],(-1.16,-.98),r"$V_\nu$",dx=-.07,halign="right")
a.text(-.47,.25,r"$g f^{abc}V_\mu^b c^c V_\mu^{\ddagger a}$",ha="center",fontsize=9.0,color=ink)
a.text(.36,.66,r"$c^\prime\partial_\mu(s_0V_\mu)_{\mathrm{rigid}}$",ha="center",fontsize=9.0,color=ink)
a.text(.21,.00,r"$\frac{g}{2} f^{abc}\lambda^{aT}C\gamma^\mu V^b_\mu\lambda^c$",ha="center",fontsize=8.6,color=ink)
a.text(-.07,-.43,r"$-g f^{abc}(\partial_\mu V_\nu^a)V_\mu^bV_\nu^c$",ha="center",fontsize=9.4,color=ink)

fig.lines.append(plt.Line2D([.065,.935],[.444,.444],transform=fig.transFigure,color="#d5dde7",lw=1))
fig.text(.065,.398,"18 full-transfer boxes: six cancel in the upper source and twelve after lower-source sewing.",fontsize=11.5,color=green)
fig.text(.065,.356,"10 endpoint boxes: five nonzero upper terms cancel against bulk; the other five are zero.",fontsize=11.5,color=green)
fig.text(.065,.294,r"Example endpoint box: squared separations $(1,14,17,21,24,1)$",fontsize=12,color=ink)
fig.text(.065,.248,r"Upper $+(1173+737i)/16$",fontsize=11.2,color=ink)
fig.text(.34,.248,r"Euler bulk $+(-1578+908i)/16$",fontsize=11.2,color=ink)
fig.text(.66,.248,r"Rigid bulk $+(405-1645i)/16$",fontsize=11.2,color=ink)
fig.text(.065,.187,r"Exact sum $=0$ in literal $bb$ normalization, units $g^4/(4\pi)^2$ with the rigid ghost stripped.",fontsize=11.4,color=ink)
fig.text(.065,.111,"These are ordinary one-loop box coefficients, not the full physical supercharge.",fontsize=10.5,color=soft)
fig.text(.065,.069,"Triangles, logarithms, local finite terms and counterterms still require separate checks.",fontsize=10.5,color=soft)
fig.savefig(d/"out/bmhv-bb-g4-all-box-cancellation.png")
