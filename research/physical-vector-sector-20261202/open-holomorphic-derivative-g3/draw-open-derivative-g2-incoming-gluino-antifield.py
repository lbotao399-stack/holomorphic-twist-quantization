#!/usr/bin/env python3
"""Article-style drawing of three ordinary BMHV gluino-antifield graphs."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"font.family":"DejaVu Sans","mathtext.fontset":"stix"})
ink, blue, accent, grey = "#182337", "#1e5c8d", "#793981", "#506477"
f=plt.figure(figsize=(13,8.2),facecolor="white")
f.text(.054,.939,r"BMHV one loop  |  Incoming gluino-antifield graphs",fontsize=23,color=ink,weight="bold")
f.text(.055,.886,r"$(\nabla_{+\dot1}b)_A b_B-b_A(\nabla_{+\dot1}b)_B,\qquad"
                  r"b_A=-\frac{1}{4}(\bar f_{++,A}+2i\lambda_A^{\ddagger-}),\qquad d=4-2\epsilon$",
        fontsize=17,color=ink)
f.text(.055,.844,r"$SU(2):\ (A,B,\lambda,V)=(1,2,2,1),\quad p=(2,1,0,-1),\quad q=(1,0,2,1),\quad "
                  r"V=(1,0,0,0),\quad \bar\lambda_{\dot1}$",fontsize=13,color=grey)

def edge(ax,a,b,mode="vector",bend=0):
    a,b=np.array(a),np.array(b);t=np.linspace(0,1,201)
    n=np.array([-(b-a)[1],(b-a)[0]])/np.linalg.norm(b-a)
    r=a+t[:,None]*(b-a)+bend*np.sin(np.pi*t)[:,None]*n
    if mode=="vector":
        u=np.gradient(r,axis=0); v=np.stack([-u[:,1],u[:,0]],axis=1)/np.linalg.norm(u,axis=1)[:,None]
        m=5+round(1.2*np.linalg.norm(b-a))
        r+=.038*np.sin(2*np.pi*m*t)[:,None]*v
    ax.plot(*r.T,color=(blue if mode=="vector" else accent),lw=1.6,
            ls=("--" if mode=="antifield" else ":" if mode=="source" else "-"))

def panel(left,title,case):
    ax=f.add_axes([left,.388,.282,.415]);ax.set(xlim=(-1.85,1.85),ylim=(-1.6,1.73));ax.axis("off")
    ax.text(0,1.64,title,ha="center",fontsize=13,color=ink,weight="bold",va="center")
    X=(-.91,0);Y=(.89,0)
    if case<2:
        edge(ax,X,Y,bend=.49);edge(ax,X,Y,bend=-.49)
    else:
        Z=(0,.88)
        edge(ax,X,Y);edge(ax,X,Z);edge(ax,Z,Y)
    if case==0:
        l=(-1.00,-.73); r=(1.56,.21); a=X;b=Y
    elif case==1:
        l=(1.56,.21); r=(-1.64,.26); a=Y;b=X
    else:
        l=(.54,1.32); r=(1.56,.21); a=Z;b=Y
    edge(ax,a,l,"antifield");edge(ax,b,r)
    if case==0:
        ax.text(-1.02,-.89,r"$\lambda^{\ddagger-}(p)$",ha="center",fontsize=13,color=accent)
    else:
        ax.text(l[0]+.07,l[1]+.03,r"$\lambda^\ddagger(p)$",ha="left" if case==2 else "center",
                fontsize=13,color=accent,va="bottom")
    ax.text(r[0],r[1]+.18,r"$V_\mu(q)$",ha="center",fontsize=13,color=blue)
    edge(ax,X,(-1.48,-.45),"source")
    ax.text(-1.50,-.62,r"$-p-q$",ha="center",fontsize=11,color=accent)
    ax.scatter(*X,s=49,marker="s",facecolor=accent,zorder=4)
    ax.scatter(*Y,s=28,c=ink,zorder=4)
    if case==2: ax.scatter(*Z,s=28,c=ink,zorder=4)
    labels=(
       ("Source: curvature and derivative connection\nwith an exterior minus gluino antifield",
        "Solid dot: ordinary Yang–Mills cubic"),
       ("Source: nonlinear curvature and derivative connection\nwith an exterior vector",
        "Solid dot: rigid curvature with exterior antifield"),
       ("Source: both linear curvatures",
        "Upper dot: rigid curvature with exterior antifield\nRight dot: ordinary Yang–Mills cubic"))
    ax.text(0,-1.12,labels[case][0],ha="center",va="top",fontsize=9.6,color=accent)
    ax.text(0,-1.54,labels[case][1],ha="center",va="top",fontsize=9.2,color=grey)

panel(.052,"(a) Source-antifield bubble",0)
panel(.359,"(b) Ordinary rigid-vertex bubble",1)
panel(.665,"(c) Ordinary rigid-vertex triangle",2)
f.text(.056,.327,r"After free Euler sewing, pole residues of (a), (b), (c):"
                  r"$\quad \frac{-1+17i}{2},\qquad-\frac{28}{3}+\frac{65i}{6},\qquad-\frac{3}{2}+\frac{5i}{6}$",
       fontsize=14,color=ink)
f.text(.056,.269,r"Coefficient of $I_3(6,6,14)$ in (c): "
                  r"$-\frac{4837+9699i}{350}$; the other incoming field, antifield, and ghost channels give"
                  r" $+\frac{4837+9699i}{350}$.",fontsize=13.5,color=ink)
f.text(.056,.200,
       r"Sum of all incoming channels: "
       r"$\left(-\frac{13}{6}+\frac{11i}{6}\right)\left(\frac{1}{\epsilon}+\log\frac{\mu^2}{6}\right)"
       r"-\frac{341}{72}+\frac{127i}{72}$",
       fontsize=17,color=ink)
f.text(.056,.133,r"Signed curvature-source units $t g^2/(4\pi)^2$, with rigid coefficient $t=1$; multiply by $-1/4$ for the literal source.",
       fontsize=11.3,color=grey)
f.text(.056,.092,"Both cycle orientations included. The total still contains a two-point logarithm; the bulk and outgoing terms are separate.",
       fontsize=11.3,color=grey)
out=Path("out/BMHV-open-color-relative-derivative-incoming-gluino-antifield-g2.png")
f.savefig(out,dpi=170)
