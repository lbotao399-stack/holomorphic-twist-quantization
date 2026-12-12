#!/usr/bin/env python3
"""Illustrate the auxiliary box and the cubic bulk bracket at a verified probe."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
H=Path(__file__).resolve().parent
r=json.loads((H/"out/bb-g3-plus-antifield-comparison-2.json").read_text())
assert r["total"]==["0","0","0"]
plt.rcParams.update({"font.family":"DejaVu Serif","mathtext.fontset":"stix"})
ink="#20344e"; blue="#35618e"; muted="#516a80"; green="#126152"
f=plt.figure(figsize=(14.5,8.7),dpi=180,facecolor="white")
f.text(.055,.936,r"BMHV one-loop $bb$: plus antifield with one vector",fontsize=24,color=ink)
f.text(.055,.888,r"$b_A=-\frac{1}{4}(\kappa_{AB}\bar f^B_{++}+2it\lambda_A^{\ddagger-})$"
                r"    |    $g^3$, two rigid ghosts    |    $\bar\lambda_{\dot1}(p),\lambda^{\ddagger+}(q),V(r)$",
       fontsize=15,color=muted)
f.text(.055,.832,"Two representative ordinary Ward topologies. Both are needed before the finite sum is taken.",fontsize=11.5,color=muted)

def line(a,p,q,style):
    p=np.array(p);q=np.array(q);d=q-p;t=np.linspace(0,1,180)
    w=p+t[:,None]*d
    if style=="V":
        n=np.array([-d[1],d[0]])/np.linalg.norm(d)
        w+=.024*np.sin(2*np.pi*max(round(8*np.linalg.norm(d)),3)*t)[:,None]*n
    a.plot(*w.T,color=blue if style=="E" else ink,lw=1.55,ls="--" if style in ("E","c") else "-")
def txt(a,x,y,s,z=10,col=ink):
    a.text(x,y,s,ha="center",va="center",fontsize=z,color=col)
def dot(a,w,source=False):
    a.scatter(*w,s=45 if source else 18,marker="s" if source else "o",c=green if source else ink,zorder=4)
def ax(i,title):
    a=f.add_axes([.048+.48*i,.35,.446,.44])
    a.set(xlim=(-1.97,1.97),ylim=(-1.06,1.56),aspect="equal");a.axis("off")
    txt(a,0,1.46,title,13,blue)
    return a
def leg(a,w,y,s,x1,y1):
    line(a,w,y,"E");txt(a,x1,y1,s,10.8,blue)
def cyc(a,n,s):
    for x,y,z in zip(n,(*n[1:],n[0]),s):line(a,x,y,z);dot(a,x)

gg=r"$\frac{g}{2}f^{abc}\lambda^{aT}C\gamma^M V_M^b\lambda^c$"
ym=r"$-g f^{abc}(\partial_M V_N^a)V_M^bV_N^c$"
dd=r"$-gD^{\ddagger a} f^{abc}V_M^b\bar\xi\gamma_5\gamma^M\lambda^c$"
rig=r"$-ig f^{abc}\lambda_a^{\ddagger+}(\Sigma^{\mu\nu}\xi)_+V_\mu^bV_\nu^c$"
p0,q0,r0=r"$\bar\lambda_{\dot1}(p)$",r"$\lambda^{\ddagger+}(q)$",r"$V(r)$"
a=ax(0,"The auxiliary-antifield source partner")
z=((0,.86),(-.84,.22),(0,-.51),(.78,.22))
cyc(a,z,("V","L","V","V"));dot(a,z[0],True)
txt(a,0,1.11,r"$\kappa_{AB}(\bar f^A_{++})_{\rm lin}(\bar f^B_{++})_{\rm lin}/16$",10,green)
leg(a,z[1],(-1.18,.45),r"$s_0D^\ddagger\ \to\ $"+q0,-1.45,.55)
leg(a,z[2],(-.51,-.76),p0,-.75,-.83)
leg(a,z[3],(1.16,.42),r0,1.38,.51)
txt(a,-1.18,-.13,dd,9.2);txt(a,.15,-.74,gg,9);txt(a,1.19,-.1,ym,9)

a=ax(1,"The vector is a tree spectator")
z=((-0.43,.41),(-.72,-.43),(.62,-.36));src=(.08,.93)
cyc(a,z,("L","V","V"));dot(a,src,True)
line(a,z[0],src,"E")
txt(a,-.76,.79,r"$\lambda_-$ Euler slot",9.6,blue)
leg(a,src,(.94,1.06),r0,1.15,1.09)
leg(a,z[1],(-1.11,-.63),p0,-1.39,-.66)
leg(a,z[2],(1.04,-.60),q0,1.33,-.68)
txt(a,.35,1.21,r"$\kappa_{AB}(\bar f^A_{++})_{\rm lin}\,(2it\lambda_B^{\ddagger-})/8$",10,green)
txt(a,-1.10,.30,gg,9);txt(a,-.84,-.84,gg,9);txt(a,.98,-.13,rig,9)
txt(a,0,-.97,r"Triangle coefficient in this bulk family: $2+6i$",10.6,green)

f.lines.append(plt.Line2D([.055,.945],[.335,.335],transform=f.transFigure,color="#d3dee9",lw=1.2))
f.text(.055,.275,r"Complete finite sum: $0$",fontsize=20,color=green)
f.text(.055,.221,r"Probe: $p=(1,0,2,0)$, $q=(0,1,0,1)$, $r=(1,-1,1,0)$; vector polarization $(0,1,1,-1)$.",fontsize=12,color=muted)
f.text(.055,.170,r"Triangle coefficient shown for squared virtualities $(2,5,7)$ in the signed replay, with $t^2g^3/(4\pi)^2$ removed.",fontsize=11.25,color=muted)
f.text(.055,.119,"Separate coefficients of boxes, triangles and logarithms cancel. Direct marked graphs also give zero.",fontsize=11.3,color=ink)
f.text(.055,.072,r"Nonzero individual amplitudes cannot be dropped just because the local $s_1(bb)$ component vanishes.",fontsize=11.3,color=ink)
f.savefig(H/"out/bmhv-bb-g3-plus-antifield-ward.png")
