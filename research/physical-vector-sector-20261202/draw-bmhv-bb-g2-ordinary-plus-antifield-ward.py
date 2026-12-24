#!/usr/bin/env python3
"""Draw the nonzero ordinary groups in the g2 plus-antifield Ward check."""
from pathlib import Path
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
H=Path(__file__).resolve().parent
assert json.loads((H/"out/bb-g2-ordinary-plus-antifield-ward-symbolic.json").read_text())["ordinary_source_1pi_ward_numerators_zero"]
plt.rcParams.update({"mathtext.fontset":"stix","font.family":"DejaVu Serif"})
f=plt.figure(figsize=(14,8.6),dpi=190,facecolor="white")
ink="#213550"; green="#135e54"; blue="#315e8c"; muted="#5c738b"
f.text(.055,.947,r"BMHV one-loop $bb$: ordinary plus-antifield Ward cancellation",fontsize=22,color=ink)
f.text(.055,.898,r"$b_A=-\frac{1}{4}(\kappa_{AB}\bar f^B_{++}+2i\lambda_A^{\ddagger-})$   |   $g^2$, two rigid ghosts, exterior $\bar\lambda_{\dot1}$ and $\lambda^{\ddagger+}$",fontsize=13,color=muted)
def line(a,p,q,k,col=ink):
    p,q=np.array(p),np.array(q); d=q-p; t=np.linspace(0,1,160)
    w=p+t[:,None]*d
    if k=="V":
        n=np.array([-d[1],d[0]])/np.linalg.norm(d)
        w+=.024*np.sin(2*np.pi*max(round(7*np.linalg.norm(d)),3)*t)[:,None]*n
    a.plot(*w.T,ls="--" if k=="c" else "-",lw=1.5,color=col)
def panel(i,title,left,right,up,lower,k="L",repeat=False):
    a=f.add_axes([.027+i*.239,.46,.230,.38])
    a.set_xlim(-1.48,1.48);a.set_ylim(-1.04,1.27);a.axis("off");a.set_aspect("equal")
    a.text(0,1.21,title,ha="center",color=blue,fontsize=11.2)
    p=(0,.68);l=(-.73,-.29);r=(.73,-.29)
    a.scatter(*p,c=green,s=44,marker="s",zorder=4)
    a.text(0,.857,r"$\frac{1}{16}\,\kappa_{AB}(\bar f^A_{++})_{\rm lin}(\bar f^B_{++})_{\rm lin}$",ha="center",fontsize=9.5,color=green)
    for w in (l,r):
        line(a,p,w,"V");a.scatter(*w,c=ink,s=14,zorder=3)
    if repeat:
        m=(0,-.29);a.scatter(*m,c=ink,s=14,zorder=3)
        line(a,l,m,"L");line(a,m,r,"c")
        a.text(0,-.50,r"$i\bar c\,\partial_M(\bar\xi\gamma^M\lambda)$",ha="center",fontsize=8.8,color=ink)
    else:line(a,l,r,k)
    for w,b,s in ((l,(-1.04,-.67),left),(r,(1.04,-.67),right)):
        line(a,w,b,"c",blue);a.text(b[0],-.85,s,ha="center",va="center",fontsize=10.5,color=blue)
    for txt,y in ((up,.13),(lower,-.06)):a.text(0,y,txt,ha="center",fontsize=8.6,color=ink)
gauge=r"$-g f^{abc}(\partial_\mu V_\nu^a)V_\mu^bV_\nu^c$"
ferm=r"$\frac{g}{2} f^{abc}\lambda^{aT} C\gamma^\mu V_\mu^b\lambda^c$"
rigid=r"$-i g\,\lambda_A^{\ddagger+}F_{ABC}(\Sigma^{\mu\nu}\xi)_+V^B_\mu V^C_\nu$"
rigid_minus=r"$-i g\,\lambda_A^{\ddagger-}F_{ABC}(\Sigma^{\mu\nu}\xi)_-V^B_\mu V^C_\nu$"
panel(0,"Vary the auxiliary antifield",r"$\bar\lambda_{\dot1}$",r"$s_0D^\ddagger$",ferm,r"$-g D^{\ddagger A}F_{ABC}V_M^B\bar\xi\gamma_5\gamma^M\lambda^C$")
panel(1,"Vary the vector antifield",r"$\bar\lambda_{\dot1}$",r"$s_0V_\mu^\ddagger$",ferm,r"$g F_{ABC}V_M^{\ddagger A}V_M^B c^C$",repeat=True)
panel(2,"Vary the vector",r"$(s_0 V_\mu)_{\bar\lambda_{\dot1}}$",r"$\lambda^{\ddagger+}$",gauge,rigid,k="V")
panel(3,"Vary the minus antifield",r"$(s_0\lambda^{\ddagger-})_{\bar\lambda_{\dot1}}$",r"$\lambda^{\ddagger+}$",rigid_minus,rigid,k="V")
f.lines.append(plt.Line2D([.057,.943],[.452,.452],transform=f.transFigure,color="#d6dfe8",lw=1.1))
f.text(.057,.407,"The signed numerator sum is zero on each route, for arbitrary physical momenta.",fontsize=14,color=green)
f.text(.057,.359,r"Each group: $1/\epsilon$ residue $=0$; explicit evanescent finite contribution $=0$.",fontsize=12,color=ink)
f.text(.057,.305,r"Example: scalar triangle with squared virtualities $(2,5,7)$; coefficients in the order drawn:",fontsize=11.2,color=muted)
f.text(.057,.244,r"$\left(\frac{3}{20}+\frac{i}{4}\right)(-1) \quad+\quad"
                  r"\left(\frac{3}{20}+\frac{i}{4}\right)\frac{1}{2}\quad+\quad"
                  r"\left(\frac{3}{20}+\frac{i}{4}\right)\frac{1}{2}\quad+\quad 0\quad=\quad 0$",fontsize=15,color=ink)
f.text(.057,.180,r"Literal $bb$ coefficients, after stripping both rigid ghosts and $g^2/(4\pi)^2$.",fontsize=11,color=muted)
f.text(.057,.110,"Ordinary 1PI source projection only; not the full one-loop differential.",fontsize=11,color=muted)
f.savefig(H/"out/bmhv-bb-g2-ordinary-plus-antifield-ward-closure.png")
