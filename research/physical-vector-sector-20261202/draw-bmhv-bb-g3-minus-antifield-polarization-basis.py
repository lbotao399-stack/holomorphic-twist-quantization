#!/usr/bin/env python3
"""Draw three representative BMHV cuts with their complete family coefficients."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

H=Path(__file__).resolve().parent
rec=json.loads((H/"out/bb-g3-marked-minus-antifield-tensor.json").read_text())
assert rec["both_integrations_agree_per_attachment"]
assert rec["exterior_gluino_rows_vector_columns"][8:12]==["0","5*I/4","5/4","0"]
plt.rcParams.update({"mathtext.fontset":"stix","font.family":"DejaVu Serif"})
fig=plt.figure(figsize=(15,8.7),dpi=180,facecolor="white")
ink="#20344e"; blue="#35618e"; green="#126152"; muted="#516a80"; hat="#70558e"
fig.text(.05,.939,r"BMHV one-loop $bb$: $g^3$ spin and vector components",fontsize=27,color=ink)
fig.text(.05,.881,r"$b_A=-\frac{1}{4}(\kappa_{AB}\bar f^B_{++}+2it\lambda_A^{\ddagger-})$"
                  r"    |    Two rigid ghosts    |    $\bar\lambda_{\dot2}(p),\lambda^{\ddagger-}(q),V_3(r)$",
       fontsize=16,color=muted)
fig.text(.05,.831,"Representative topology in each family. The coefficients below sum all cuts in that family.",fontsize=12,color=muted)
gg=r"$\frac{g}{2}f^{abc}\lambda^{aT}C\gamma^M V_M^b\lambda^c$"
ym=r"$-g f^{abc}(\partial_M V_N^a)V_M^bV_N^c$"
rig=r"$ig f^{abc}\lambda_a^{\ddagger-}(\Sigma^{\mu\nu}\xi)_-V_\mu^bV_\nu^c$"
gau=r"$g f^{abc}\lambda_a^{\ddagger-}c^b\lambda_-^c$"
mix=r"$i c'\partial_M(\bar\xi\gamma^M\lambda)$"
mark=r"$\bar f_{++}(C\gamma_5\hat\gamma^m\widehat{\nabla}_m\lambda)_-$"
mark_a=r"$\lambda^{\ddagger-}(C\gamma_5\hat\gamma^m g[\widehat V_m,\lambda])_-$"
vp=r"$V_3(r)$"; gp=r"$\bar\lambda_{\dot2}(p)$"; dq=r"$\lambda^{\ddagger-}(q)$"

def line(a,p,q,s):
    p=np.array(p);q=np.array(q);d=q-p;t=np.linspace(0,1,180)
    w=p+t[:,None]*d
    if s in ("V","hat"):
        normal=np.array([-d[1],d[0]])/np.linalg.norm(d)
        w+=.022*np.sin(2*np.pi*max(round(7*np.linalg.norm(d)),3)*t)[:,None]*normal
    a.plot(*w.T,lw=1.55,ls="--" if s in ("c","ext") else "-",
           color=hat if s=="hat" else blue if s=="ext" else ink)
def dots(a,vertex):
    for i,z in enumerate(vertex):
        a.scatter(*z,s=49 if not i else 17,marker="s" if not i else "o",c=green if not i else ink,zorder=4)
def text(a,x,y,label,sz=9,col=ink):
    a.text(x,y,label,ha="center",va="center",color=col,fontsize=sz)
def ax(n,title):
    a=fig.add_axes([.024+.319*n,.31,.315,.49]);a.set(xlim=(-1.66,1.66),ylim=(-1.1,1.65),aspect="equal")
    a.axis("off");text(a,0,1.51,title,12,blue)
    return a
def cycle(a,z,kind):
    for x,y,s in zip(z,(*z[1:],z[0]),kind):line(a,x,y,s)
    dots(a,z)
def leaf(a,p,q,l,x,y):line(a,p,q,"ext");text(a,x,y,l,10,blue)

a=ax(0,"Minus antifield at the insertion")
z=((0,.84),(-.68,-.32),(.68,-.32))
cycle(a,z,("hat","hat","L"))
leaf(a,z[0],(.79,1.01),dq,1.04,1.02)
leaf(a,z[1],(-1.13,-.57),vp,-1.25,-.63)
leaf(a,z[2],(1.1,-.57),gp,1.2,-.66)
text(a,-.13,1.21,mark_a,9.75,green)
text(a,-.92,.04,ym,8.25);text(a,.9,.03,gg,8.45)
text(a,0,-1.01,r"$-5i/4$",15,green)

a=ax(1,"Rigid curvature vertex")
z=((0,.86),(-.77,.20),(0,-.51),(.77,.20))
cycle(a,z,("L","V","V","V"))
leaf(a,z[1],(-1.16,.35),gp,-1.27,.48)
leaf(a,z[2],(.06,-.79),vp,.07,-.87)
leaf(a,z[3],(1.20,.34),dq,1.33,.46)
text(a,0,1.21,mark,10,green);text(a,-.96,-.15,gg,8.05)
text(a,-.60,-.64,ym,8.2);text(a,1.05,-.18,rig,7.7)
text(a,0,-1.01,r"$-i/12$",15,green)

a=ax(2,"Gauge antifield and shifted mixing")
z=((0,.87),(-.77,.35),(-.49,-.41),(.51,-.41),(.78,.35))
cycle(a,z,("V","V","L","c","L"))
leaf(a,z[1],(-1.17,.46),vp,-1.28,.58)
leaf(a,z[2],(-.84,-.60),gp,-1.04,-.70)
leaf(a,z[4],(1.21,.48),dq,1.37,.57)
text(a,0,1.21,mark,10,green);text(a,-1.07,.03,ym,8.1)
text(a,-.79,-.84,gg,8.15);text(a,.68,-.66,mix,8.35)
text(a,1.11,.04,gau,8.25)
text(a,0,-1.01,r"$+i/12$",15,green)

fig.lines.append(plt.Line2D([.05,.95],[.303,.303],transform=fig.transFigure,color="#d3dee9",lw=1.2))
fig.text(.05,.241,r"Finite sum: $-5i/4$",fontsize=19,color=green)
fig.text(.05,.181,r"$SU(2)$ colors $(1,2,3)$, all entries at each of two off-shell momentum triples; literal $bb$ with $t^2g^3/(4\pi)^2$ stripped.",
         fontsize=12,color=muted)
fig.text(.05,.128,r"Full finite rows for $V_0,V_1,V_2,V_3$:  $\bar\lambda_{\dot1}:(0,5i/4,5/4,0)$;  $\bar\lambda_{\dot2}:(-5/4,0,0,-5i/4)$.",
         fontsize=11.6,color=ink)
fig.text(.05,.074,"Ordinary Ward diagrams match the marked tensor at these two momentum triples. The ordinary result is not yet general in momenta.",
         fontsize=11.6,color=ink)
fig.savefig(H/"out/bmhv-bb-g3-minus-antifield-polarization-basis.png")
