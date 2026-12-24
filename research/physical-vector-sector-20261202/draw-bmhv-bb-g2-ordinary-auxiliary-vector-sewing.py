#!/usr/bin/env python3
"""Draw the two computed one-loop BV source partners."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

H=Path(__file__).resolve().parent
assert json.loads((H/"out/bb-g2-ordinary-auxiliary-vector-numerator-identity.json").read_text())["barred_numerator_identity"]
plt.rcParams.update({"mathtext.fontset":"stix","font.family":"DejaVu Serif"})
f=plt.figure(figsize=(13.0,8.0),dpi=205,facecolor="white")
navy="#20314a"; green="#13685c"; blue="#305b88"; pale="#58708a"
f.text(.057,.945,r"BMHV one-loop $bb$: two ordinary antifield partners",fontsize=22,color=navy)
f.text(.057,.893,r"$b_A=-\frac{1}{4}(\kappa_{AB}\bar f^B_{++}+2i\lambda_A^{\ddagger-})$; physical Majorana SYM, order $g^2$",fontsize=13,color=pale)

def axes(pos,title):
    a=f.add_axes(pos); a.set_xlim(-1.6,1.6); a.set_ylim(-1.18,1.48); a.axis("off"); a.set_aspect("equal")
    a.text(0,1.36,title,ha="center",fontsize=12,color=blue)
    return a

def line(a,p,q,kind,color=navy):
    p,q=np.array(p),np.array(q); d=q-p;t=np.linspace(0,1,200)
    to=p+t[:,None]*d
    if kind=="V":
        n=np.array([-d[1],d[0]])/np.linalg.norm(d)
        to+=.027*np.sin(2*np.pi*max(round(7*np.linalg.norm(d)),3)*t)[:,None]*n
    a.plot(*to.T,color=color,lw=1.6,ls="--" if kind=="c" else "-")

def dot(a,p):
    a.scatter(*p,c=navy,s=17,zorder=3)

def source(a,p):
    a.scatter(*p,c=green,s=62,marker="s",zorder=4)
    a.text(p[0],p[1]+.16,r"$\frac{1}{16}(\kappa_{AB}\bar f^B_{++})_{\rm linear}(\bar f^{A}_{++})_{\rm linear}$",ha="center",fontsize=11,color=green)

def leg(a,p,q,t,typ):
    line(a,p,q,typ,blue)
    a.text(q[0],q[1]-.16,t,ha="center",fontsize=13,color=blue)

a=axes([.034,.393,.46,.448],"Auxiliary antifield: primitive triangle")
q=np.array([(0,.83),(-.78,-.33),(.78,-.33)])
source(a,q[0]);dot(a,q[1]);dot(a,q[2])
for i,j,k in [(0,1,"V"),(0,2,"V"),(1,2,"L")]:line(a,q[i],q[j],k)
leg(a,q[1],(-1.12,-.81),r"$\bar\lambda_{\dot 1}$","L")
leg(a,q[2],(1.12,-.81),r"$D^\ddagger$","c")
a.text(0,.17,r"$\frac{g}{2}f^{abc}\lambda^{aT}C\gamma^\mu V_\mu^b\lambda^c$",ha="center",fontsize=10,color=navy)
a.text(0,-.10,r"$-gD^{\ddagger A}F_{ABC}V_M^B\bar\xi\gamma_5\gamma^M\lambda^C$",ha="center",fontsize=10,color=navy)

a=axes([.506,.393,.46,.448],"Vector antifield: one repeated loop route")
q=np.array([(0,.83),(-.82,-.37),(0,-.37),(.82,-.37)])
source(a,q[0])
for x in q[1:]:dot(a,x)
for i,j,k in [(0,1,"V"),(0,3,"V"),(1,2,"L"),(2,3,"c")]:line(a,q[i],q[j],k)
leg(a,q[1],(-1.13,-.81),r"$\bar\lambda_{\dot 1}$","L")
leg(a,q[3],(1.13,-.81),r"$V_\nu^\ddagger$","c")
a.text(0,.18,r"$\frac{g}{2}f^{abc}\lambda^{aT}C\gamma^\mu V_\mu^b\lambda^c$",ha="center",fontsize=9.6,color=navy)
a.text(0,.03,r"$g F_{ABC}V_M^{\ddagger A}V_M^B c^C$",ha="center",fontsize=9.6,color=navy)
a.text(0,-.64,r"$i\bar c\,\partial_M(\bar\xi\gamma^M\lambda)$",ha="center",fontsize=10.5,color=navy)

f.lines.append(plt.Line2D([.06,.94],[.386,.386],transform=f.transFigure,color="#d6dfe8",lw=1.1))
f.text(.06,.331,r"After sewing to the plus curvature row, the right amplitude is exactly half the left.",fontsize=14,color=green)
f.text(.06,.278,r"The ratio holds for arbitrary nonexceptional momenta, before the ordinary BV signs.",fontsize=12,color=navy)
f.text(.06,.220,r"For both amplitudes: $1/\epsilon$ residue $=0$; explicit evanescent finite term $=0$.",fontsize=12,color=navy)
f.text(.06,.168,r"At squared virtualities $(2,5,7)$ of the displayed probe, the scalar triangle coefficient is $3/20+i/4$ on the left.",fontsize=11,color=navy)
f.text(.06,.122,r"Coefficient for literal $bb$ in units of $g^2/(4\pi)^2$, with rigid ghosts stripped. The complete Ward sum remains open.",fontsize=10.8,color=pale)
f.savefig(H/"out/bmhv-bb-g2-ordinary-auxiliary-vector-sewing.png")
