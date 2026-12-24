#!/usr/bin/env python3
"""Draw the verified two-point Euler bulk graph sewn to the actual relative source."""
import argparse,json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import sympy as S

p=argparse.ArgumentParser()
p.add_argument("bulk",type=Path)
p.add_argument("output",type=Path)
a=p.parse_args()
j=json.loads(a.bulk.read_text())
r=next(x for x in j["channels"] if x["spectator"]=="123" and x["which"]=="Euler")
pole,bar,hat=map(lambda d:-S.sympify(d)/4,r["total"])
assert pole==1-S.I
assert S.expand(bar+hat-(1-S.I)*(S.Symbol("log_mu2")-S.log(5)+1))==0
assert j["literal_before_counterterms"]=="-479/96 - 391*I/96"

plt.rcParams.update({"font.family":"DejaVu Sans","mathtext.fontset":"stix"})
fig=plt.figure(figsize=(10.8,7.9),dpi=180,facecolor="#fffdfa")
ax=fig.add_axes((0,0,1,1),xlim=(0,10.8),ylim=(0,7.9))
ax.axis("off")
dark="#1b2533"; blue="#285f95"; slate="#526274"
label=lambda s,x,y,**kw:ax.text(x,y,s,color=kw.pop("color",dark),**kw)
label("One-loop BMHV  |  Relative holomorphic derivative",.65,7.32,fontsize=20,weight="bold")
label("A computed bulk Euler sewing at order $g^4$",.65,6.87,fontsize=14,color=slate)
def line(x,y,u,v,**kw):ax.plot([x,u],[y,v],**kw)
def osc(x,y,u,v,n=8):
    t=np.linspace(0,1,320); d=np.hypot(u-x,v-y)
    a=.065*np.sin(2*np.pi*n*t)*np.sin(np.pi*t)**.25
    ax.plot(x+(u-x)*t-a*(v-y)/d,y+(v-y)*t+a*(u-x)/d,color=blue,lw=1.7)
S0=(3.5,4.96); L=(5.47,4.96); R=(7.78,4.96)
label(r"$(\nabla_{+\dot1}b)_1 b_2-b_1(\nabla_{+\dot1}b)_2$",S0[0]-.15,6.49,ha="center",fontsize=15)
label(r"$b_a=-\frac{1}{4}(\bar f_{++,a}+2i\lambda_a^{\ddagger-})$",S0[0]-.15,6.11,ha="center",fontsize=14)
for i,(end,y,c) in enumerate(((1.73,5.55,2),(1.58,4.96,3),(1.73,4.37,3)),1):
    osc(*S0,end,y,5)
    label(r"$V_{" + str(i)+r"},\ a="+str(c)+"$",end-.12,y,ha="right",va="center",fontsize=13)
line(*S0,*L,c=slate,lw=1.6,linestyle=(0,(3,4)))
label(r"$\lambda^{\ddagger-}$ paired to Euler variation",4.48,4.17,ha="center",fontsize=10,color=slate)
ax.scatter(*S0,c=dark,s=63,zorder=4,marker="s")
t=np.linspace(np.pi,0,300)
x=6.625+1.155*np.cos(t)
y=4.96+.72*np.sin(t)
ax.plot(x,y,c=dark,lw=1.8)
label("internal gluino",6.62,5.80,ha="center",fontsize=11)
x-=.065*np.sin(16*t)*np.cos(t)
y=4.96-(.72+.065*np.sin(16*t))*np.sin(t)
ax.plot(x,y,c=blue,lw=1.7)
label("internal gluon",6.62,4.00,ha="center",fontsize=11,color=blue)
ax.scatter([L[0],R[0]],[L[1],R[1]],c=dark,s=31,zorder=4)
line(*R,9.40,4.96,c=dark,lw=1.8)
label(r"$\bar\lambda$, color 1",9.95,4.96,ha="center",va="center",fontsize=12)
label("Both black dots: ordinary Majorana gluino–gluon vertices",5.76,3.61,ha="center",fontsize=11,color=slate)
line(.65,3.29,10.15,3.29,c="#d6d9dc",lw=1)
label("Two-point Euler bubble",.66,2.95,fontsize=14,weight="bold")
label(r"$\left(1-i\right)\left[\frac{1}{\epsilon}+\log\!\left(\frac{\mu^2}{p_0^2}\right)+1\right]\,\frac{g^4}{(4\pi)^2}$",.66,2.29,fontsize=20)
label(r"Both routings, including explicit evanescent terms; $p_0^2=5$ at the fixed projection.",.66,1.81,fontsize=11,color=slate)
label("Complete projected result after all graphs and counterterms",.66,1.25,fontsize=13,weight="bold")
label(r"$\left(-\frac{479}{96}-\frac{391i}{96}\right)\frac{g^4}{(4\pi)^2}$",.66,.62,fontsize=20)
label("Unit rigid ghost coefficient. Literal operator normalization in both lines.",5.0,.72,fontsize=10,color=slate)
fig.savefig(a.output,dpi=180)
