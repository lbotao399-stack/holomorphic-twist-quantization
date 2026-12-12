#!/usr/bin/env python3
"""Draw the actually evaluated incoming box, not the full Ward sum."""
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
fig, ax=plt.subplots(figsize=(12.6,7.1),dpi=170)
fig.patch.set_facecolor("#fbfcff")
ax.set_xlim(0,12.6); ax.set_ylim(0,7.1); ax.axis("off")
nav, blue, red, muted="#122139","#244764","#873744","#44556b"
def wave(a,b,n=8):
    a,b=np.array(a),np.array(b)
    d=b-a; perp=np.array([-d[1],d[0]])/np.linalg.norm(d)
    t=np.linspace(0,1,200)
    xy=a[:,None]+d[:,None]*t+0.07*perp[:,None]*np.sin(2*np.pi*n*t)
    ax.plot(*xy,c=nav,lw=1.7,zorder=1)
def txt(x,y,s,fs=14,c=nav,**kw):
    ax.text(x,y,s,fontsize=fs,color=c,va="center",**kw)
txt(.35,6.72,"PHYSICAL ONE-LOOP BMHV",12,blue,weight="bold")
txt(.35,6.25,r"Incoming gauge box at order $g^3$",26,nav,weight="bold")
txt(.35,5.75,r"Source: $(\nabla_{+\dot 1} b)_A b_B-b_A(\nabla_{+\dot 1} b)_B$."
    r"  $b_A=-(\bar f_{++,A}+2i\lambda_A^{\ddagger-})/4$.",15)
a,b,c,d=(2.0,4.62),(4.35,4.62),(4.35,2.28),(2.0,2.28)
for x,y in ((a,b),(b,c),(c,d),(d,a)):
    wave(x,y,7)
wave(b,(5.15,5.16),4);wave(c,(5.15,1.75),4);wave(d,(1.16,1.75),4)
ax.scatter(*a,s=130,marker="s",c=red,zorder=4)
for xy in (b,c,d):ax.scatter(*xy,s=37,c=nav,zorder=5)
txt(.35,5.05,"Source insertion",13,red)
txt(.35,4.72,"plain-derivative part",11,muted)
txt(2.97,5.38,r"$V\mapsto-2\bar\lambda$ at the first exterior leg",11,muted)
txt(5.18,5.15,r"$\bar\lambda$",16)
txt(5.21,1.7,r"$V_1$",16)
txt(.82,1.67,r"$V_2$",16)
for x,y in ((4.78,4.35),(4.78,2.45),(.87,2.45)):
    txt(x,y,r"$V^3$ vertex",10,muted)
ax.plot([6.1,6.1],[1.26,5.14],c="#c4ccd7",lw=1)
txt(6.46,4.98,"This diagram group",18,blue,weight="bold")
txt(6.46,4.53,"One fixed external ordering",12,muted)
txt(6.46,4.06,r"Coefficient of $1/\epsilon$",13)
txt(6.46,3.62,r"$\frac{47}{96}+\frac{11}{48}i$",20)
txt(6.46,3.04,r"Barred finite term at $\mu^2=1$  (no explicit hats)",13)
txt(6.46,2.62,r"$-0.465683+0.352710i$",20)
txt(6.46,2.05,r"Both in units $g^3/(4\pi)^2$ for the literal source.",12,muted)
txt(.35,.92,r"SU(2): $(A,B,\bar\lambda,V_1,V_2)=(1,2,1,1,3)$; nonzero source transfer $=(0,-4,-1,-3)$.",12,muted)
txt(.35,.46,"The box contribution is not a local correction by itself. The finite bulk Ward bracket is still open.",12,red)
fig.subplots_adjust(left=.015,right=.995,bottom=.02,top=.98)
fig.savefig(sys.argv[1],facecolor=fig.get_facecolor(),bbox_inches="tight",pad_inches=0.18)
