#!/usr/bin/env python3
"""Draw three representative cuts with their complete family coefficients."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
H=Path(__file__).resolve().parent
receipt=json.loads((H/"out/bb-g2-marked-minus-antifield-ward.json").read_text())
assert receipt["parameter_shift_and_taylor_equal_per_attachment"]
assert receipt["literal_bb_physical_antifield_marked_sum"][2]=="-p1/3 + I*p2/3 + 5*q1/6 - 5*I*q2/6"
plt.rcParams.update({"mathtext.fontset":"stix","font.family":"DejaVu Serif"})
ink="#20344e"; blue="#35618e"; green="#126152"; muted="#516a80"
f=plt.figure(figsize=(14.5,8.4),dpi=190,facecolor="white")
f.text(.052,.934,r"BMHV one-loop $bb$: gluino and minus antifield",fontsize=25,color=ink)
f.text(.052,.882,r"$b_A=-\frac{1}{4}(\kappa_{AB}\bar f^B_{++}+2it\lambda_A^{\ddagger-})$"
                  r"   |   $g^2$, two rigid ghosts   |   $\bar\lambda_{\dot1}(p),\lambda^{\ddagger-}(q)$",
       fontsize=15,color=muted)
f.text(.052,.830,"Representative cut in each panel; the coefficient below it sums that entire family.",fontsize=11.5,color=muted)
gvertex=r"$\frac{g}{2} f^{abc}\lambda^{aT}C\gamma^\mu V_\mu^b\lambda^c$"
rvertex=r"$+ig f^{abc}\lambda_a^{\ddagger-}(\Sigma^{\mu\nu}\xi)_-V_\mu^bV_\nu^c$"
cvertex=r"$+g f^{abc}\lambda_a^{\ddagger-}c^b\lambda^c_-$"
mix=r"$i c'\partial_M(\bar\xi\gamma^M\lambda)$"
mark=r"$(C\gamma_5\hat\gamma^m\widehat{\nabla}_m\lambda)_-$"
spect=r"$\lambda^{\ddagger-}$"+mark
withf=(r"$\bar f_{++}$"+mark)
def line(a,p,q,k,arc=0):
    p,q=np.array(p),np.array(q); d=q-p; t=np.linspace(0,1,200)
    norm=np.array([-d[1],d[0]])/np.linalg.norm(d)
    wiggle=.024*np.sin(2*np.pi*max(round(8*np.linalg.norm(d)),3)*t) if k=="V" else 0
    w=p+t[:,None]*d+(arc*np.sin(np.pi*t)+wiggle)[:,None]*norm
    a.plot(*w.T,ls="--" if k in ("c","E") else "-",color=blue if k=="E" else ink,lw=1.55)
def node(a,w,mark=False):
    a.scatter(*w,s=50 if mark else 20,marker="s" if mark else "o",c=green if mark else ink,zorder=4)
def txt(a,x,y,s,size=9.1,col=ink,ha="center"):
    a.text(x,y,s,ha=ha,va="center",fontsize=size,color=col)
def axes(i,title):
    a=f.add_axes([.032+i*.317,.32,.303,.47]);a.axis("off")
    a.set(xlim=(-1.6,1.6),ylim=(-1.2,1.65),aspect="equal")
    txt(a,0,1.52,title,12,blue)
    return a
a=axes(0,"Antifield at the insertion")
s=(0,.92);d=(0,-.32)
line(a,s,d,"L",.38);line(a,s,d,"V",-.38)
line(a,s,(.94,1.17),"E");line(a,d,(.96,-.69),"E")
txt(a,0,1.29,spect,10,green);txt(a,1.13,1.21,r"$\lambda^{\ddagger-}(q)$",9.7,blue)
txt(a,1.12,-.76,r"$\bar\lambda_{\dot1}(p)$",9.7,blue);txt(a,-.20,-.78,gvertex)
node(a,s,True);node(a,d)
txt(a,0,-1.10,r"$-(p_1-i p_2)$",14,green)
a=axes(1,"Rigid curvature vertex")
s=(0,.89);l=(-.71,-.30);r=(.71,-.30)
line(a,s,l,"L");line(a,s,r,"V");line(a,l,r,"V")
line(a,l,(-1.12,-.53),"E");line(a,r,(1.12,-.53),"E")
txt(a,0,1.22,withf,10,green)
txt(a,-1.11,-.69,r"$\bar\lambda_{\dot1}(p)$",9.7,blue);txt(a,1.10,-.69,r"$\lambda^{\ddagger-}(q)$",9.7,blue)
txt(a,-.85,.07,gvertex,8.2);txt(a,.89,.06,rvertex,8.0)
node(a,s,True);node(a,l);node(a,r)
txt(a,0,-1.10,r"$\frac{1}{3}(p_1-i p_2)+\frac{2}{3}(q_1-i q_2)$",14,green)
a=axes(2,"Gauge antifield and shifted mixing")
s=(0,.95);l=(-.64,.23);d=(0,-.46);r=(.64,.23)
line(a,s,l,"V");line(a,l,d,"L");line(a,d,r,"c");line(a,r,s,"L")
line(a,l,(-1.08,.29),"E");line(a,d,(.68,-.62),"E")
txt(a,0,1.25,withf,10,green)
txt(a,-1.14,.47,r"$\bar\lambda_{\dot1}(p)$",9.7,blue);txt(a,.94,-.65,r"$\lambda^{\ddagger-}(q)$",9.7,blue)
txt(a,-.96,-.10,gvertex,8.2);txt(a,1,.55,mix,8.6);txt(a,-.47,-.72,cvertex,9.0)
node(a,s,True);node(a,l);node(a,d);node(a,r)
txt(a,0,-1.10,r"$\frac{1}{3}(p_1-i p_2)+\frac{1}{6}(q_1-i q_2)$",14,green)
f.lines.append(plt.Line2D([.052,.948],[.310,.310],transform=f.transFigure,color="#d3dee9",lw=1.2))
f.text(.052,.246,r"Finite sum: $-\frac{1}{3}(p_1-i p_2)+\frac{5}{6}(q_1-i q_2)$",fontsize=18,color=green)
f.text(.052,.188,r"Literal $bb$ in the real $SU(2)$ diagonal color component, after removing $t^2g^2/(4\pi)^2$.",fontsize=12,color=muted)
f.text(.052,.131,r"The two momenta are independent; the insertion carries $-p-q$. The $1/\epsilon$ residue vanishes in each marked family.",fontsize=11.6,color=ink)
f.text(.052,.075,"The ordinary 1PI source and bulk calculation gives the same coefficient at separate nonexceptional checks.",fontsize=11.6,color=ink)
f.savefig(H/"out/bmhv-bb-g2-minus-antifield-ward.png")
