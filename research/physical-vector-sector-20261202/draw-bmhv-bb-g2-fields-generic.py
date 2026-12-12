#!/usr/bin/env python3
"""Plot the mixed vector-antifield graph that closes the ordinary bb Ward sum."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
plt.rcParams.update({"font.family":"DejaVu Serif","mathtext.fontset":"cm"})
fig,ax=plt.subplots(figsize=(11,6.6),facecolor="white")
fig.subplots_adjust(left=.10,right=.90,top=.80,bottom=.26)
ax.set(xlim=(-3.4,3.4),ylim=(-1.8,2.1),aspect="equal");ax.axis("off")
ink="#182637";blue="#314A74";brick="#9B3434";green="#205D55"
A=(-1.15,1.07);B=(1.18,1.07);C=(1.18,-.63);D=(-1.15,-.63)
def wave(a,b):
    a,b=map(np.asarray,(a,b));t=np.linspace(0,1,300);q=b-a
    u=np.array((-q[1],q[0]))/np.linalg.norm(q)
    ax.plot(*(a[:,None]+q[:,None]*t+u[:,None]*.046*np.sin(2*np.pi*9*t)),color=blue,lw=1.3)
def line(a,b,color,style="-",arrow=False):
    ax.plot(*np.array([a,b]).T,color=color,linestyle=style,lw=1.3)
    if arrow:
        a,b=map(np.array,(a,b));p=(a+b)/2
        ax.annotate('',xy=p+.095*(b-a),xytext=p-.095*(b-a),arrowprops={"arrowstyle":"->","lw":1.3,"color":color})
wave(A,B);wave(D,A)
line(B,C,ink)
line(C,D,green,(0,(2,2)),arrow=True)
line(B,(2.18,1.52),ink)
line(D,(-2.20,-1.08),brick,(0,(4,2)))
for r,size,c in ((A,.082,brick),(B,.049,ink),(C,.069,green),(D,.049,ink)):
    ax.add_patch(Circle(r,size,color=c,zorder=5))
ax.text(-1.18,1.65,r'$\left.\frac{1}{16}\sum_A(\bar f_{++,A})^2\right|_{V^2}$',color=ink,ha="center",fontsize=17)
ax.text(.00,1.70,r'$g\,\bar\lambda\gamma^\mu[V_\mu,\lambda]/2$',ha="left",color=ink,fontsize=14)
ax.text(2.12,1.55,r'$\bar\lambda_{\dot{1}}^{\,1}(p)$',ha="left",color=ink,fontsize=15)
ax.text(-1.55,-.50,r'$g V^{\ddagger\mu}[V_\mu,c]$',ha="right",color=ink,fontsize=15)
ax.text(-2.18,-1.29,r'$V^{\ddagger\,1}(q)\ \to\ V^1(q)$',ha="center",color=ink,fontsize=15)
ax.text(2.48,-.52,r"$c'\,\partial^\mu(s_0 V_\mu)$",ha="center",color=green,fontsize=15)
ax.text(2.48,-.90,'quadratic mixing',ha="center",color=green,fontsize=11)
ax.text(1.44,.03,'gluino',ha="left",color=ink,fontsize=11)
ax.text(0,-.94,'ghost',ha="center",color=green,fontsize=11)
ax.text(0,.22,'Ghost and gluino share\nthe same loop momentum',ha="center",color=green,fontsize=9)
fig.suptitle(r'Contracted $bb$: the two-field Ward sum',fontsize=22,y=.96,color=ink,fontweight="bold")
fig.text(.5,.879,r'$\bar\lambda(p),V(q)$, nonzero insertion transfer $-p-q$; Majorana BMHV, $d=4-2\epsilon$.',
         ha="center",color=ink,fontsize=12)

fig.text(.5,.219,r'Ordinary vector-antifield diagram (after Euler replacement): nonzero scalar triangle coefficient.',
         ha="center",color=ink,fontsize=12)
fig.text(.5,.162,r'Summed order-$g^2$ $s_1(bb)$, $\bar\lambda_{\dot1}V_0$: $\frac{i}{12}\left[(p_1-ip_2)^2+2(p_1-ip_2)(q_1-iq_2)+6(q_1-iq_2)^2\right]$',
         ha="center",color=brick,fontsize=15)
fig.text(.5,.097,r'Triangle, log and pole terms cancel after summing. Common $t g^2/(4\pi)^2$ omitted; $t$ is the rigid ghost.',
         ha="center",color=ink,fontsize=11)
fig.savefig("out/bmhv-bb-g2-fields-generic.png",dpi=200)
