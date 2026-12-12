#!/usr/bin/env python3
"""Draw the bulk diagrams and the bare open-derivative Ward assembly."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"font.family":"DejaVu Sans","mathtext.fontset":"stix"})
ink,blue,accent,ghost,grey="#16213b","#155994","#793981","#9b4118","#4b6077"
fig=plt.figure(figsize=(13.2,8.3),facecolor="white")
fig.text(.054,.937,"BMHV one loop  |  Bulk sewings and the local Ward sum",fontsize=22,color=ink,weight="bold")
fig.text(.055,.892,r"$(\nabla_{+\dot1}b)_A b_B-b_A(\nabla_{+\dot1}b)_B,\qquad"
        r"b_A=-\frac{1}{4}(\bar f_{++,A}+2i\lambda_A^{\ddagger-}),\qquad d=4-2\epsilon$",fontsize=16,color=ink)
fig.text(.055,.848,r"$SU(2):\ (A,B,\lambda,V)=(1,2,2,1),\quad p=(2,1,0,-1),\quad"
        r"q=(1,0,2,1),\quad V=(1,0,0,0),\quad\bar\lambda_{\dot1}$",fontsize=13,color=grey)

def diagram(box,rigid):
    ax=fig.add_axes(box)
    ax.set(xlim=(-3.15,3.0),ylim=(-1.57,1.67))
    ax.axis("off")
    def edge(a,b,kind,bend=0):
        a,b=np.array(a),np.array(b);u=b-a;t=np.linspace(0,1,300)
        n=np.array([-u[1],u[0]])/np.linalg.norm(u)
        r=a+t[:,None]*u+bend*np.sin(np.pi*t)[:,None]*n
        if kind=="V":
            r+=.048*np.sin(2*np.pi*(7 if bend else 5)*t)[:,None]*n
        col={"V":blue,"lambda":ink,"ghost":ghost,"sew":accent,"source":accent}[kind]
        ls={"ghost":"--","sew":"-.","source":":"}.get(kind,"-")
        ax.plot(*r.T,color=col,ls=ls,lw=1.7)
        if kind=="ghost":
            a0,b0=r[110],r[137]
            ax.annotate("",xy=b0,xytext=a0,arrowprops=dict(arrowstyle="->",color=ghost,lw=1.4))
    X=(-2.07,-.08);A=(-.85,-.08);B=(1.48,-.08)
    edge(X,A,"sew")
    edge(X,(-2.85,.42),"V")
    edge(X,(-2.8,-.57),"source")
    edge(B,(2.47,-.08),"lambda")
    ax.scatter(*X,s=53,marker="s",color=accent,zorder=5)
    ax.scatter(*(np.array([A,B]).T),s=27,color=ink,zorder=5)
    ax.text(-2.8,.58,r"$V_\mu(q)$",ha="center",fontsize=13,color=blue)
    ax.text(-2.77,-.87,r"$-p-q$",ha="center",fontsize=12,color=accent)
    ax.text(2.42,.11,r"$\bar\lambda_{\dot1}(p)$",ha="center",fontsize=13,color=ink)
    if rigid:
        C=(.30,1.00)
        edge(A,B,"V",bend=-.44)
        edge(A,C,"ghost")
        edge(C,B,"lambda")
        ax.scatter(*C,s=55,facecolor="white",edgecolor=ghost,zorder=5,linewidth=1.6)
        ax.text(.3,1.23,r"$-i\,\bar\xi\gamma_\mu\lambda\,\partial^\mu c'$",ha="center",fontsize=12,color=ghost)
        ax.text(-1.47,.14,r"$V/V^\ddagger$",ha="center",fontsize=12,color=accent)
        ax.text(-.77,-.72,r"$g f^{abc}V_\mu^b c^c V_\mu^{\ddagger a}$",ha="center",fontsize=11,color=ink)
    else:
        edge(A,B,"V",bend=.64)
        edge(A,B,"lambda",bend=-.61)
        ax.text(-1.47,.14,r"$\lambda^\ddagger/\lambda$",ha="center",fontsize=12,color=accent)
    ordinary_label="Right dot: " if rigid else "Both dots: "
    ax.text(1.49,-.98,ordinary_label+r"$\frac{g}{2} f^{abc}\lambda^{aT}C_d\gamma^\mu V_\mu^b\lambda^c$",
            fontsize=11,ha="center",color=ink)
    ax.text(-2.05,-1.26,"Square: quadratic\nrelative-derivative source",fontsize=9.5,ha="center",color=accent)

fig.text(.081,.791,"(a) Rigid vector-antifield form factor",fontsize=14,weight="bold",color=ink)
fig.text(.554,.791,"(b) Gluino self-energy",fontsize=14,weight="bold",color=ink)
diagram([.054,.418,.434,.353],True)
diagram([.532,.418,.434,.353],False)
fig.text(.055,.378,r"Bulk (a): $(-2+4i)\,[1/\epsilon+\log(\mu^2/6)+2]$",fontsize=14,color=ink)
fig.text(.536,.378,r"Bulk (b): $(2-4i)\,[1/\epsilon+\log(\mu^2/6)+1]$",fontsize=14,color=ink)
fig.text(.055,.315,r"Incoming: $\left(-\frac{13}{6}+\frac{11i}{6}\right)[1/\epsilon+\log(\mu^2/6)]"
                    r"-\frac{341}{72}+\frac{127i}{72}$",fontsize=14,color=ink)
fig.text(.536,.315,r"Outgoing: $\left(-\frac{13}{6}+\frac{11i}{6}\right)[1/\epsilon+\log(\mu^2/6)]"
                    r"-\frac{34}{9}+\frac{61i}{18}$",fontsize=14,color=ink)
fig.text(.055,.235,r"Incoming $+$ bulk $-$ outgoing $=-\frac{71}{24}+\frac{19i}{8}$"
                    r" $=$ independently computed marked amplitude",fontsize=17,color=ink)
fig.text(.055,.164,r"Signed curvature-source units $t g^2/(4\pi)^2$, rigid coefficient $t=1$;"
                    r" the literal relative $b$ source gives $\frac{71}{96}-\frac{19i}{32}$ in the same units.",fontsize=11.5,color=grey)
fig.text(.055,.114,"All four tested projections match. This is the bare two-field Ward sum, before a separate source-counterterm audit.",
         fontsize=11.5,color=grey)
fig.savefig(Path("out/BMHV-open-relative-derivative-two-point-ward-g2.png"),dpi=168)
