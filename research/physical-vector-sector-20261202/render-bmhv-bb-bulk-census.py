"""Draw the directly evaluated bulk connection contributions."""
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.patches import FancyBboxPatch
from math import pi, sin

plt.rcParams.update({"mathtext.fontset": "stix", "font.family": "DejaVu Sans",
                     "svg.hashsalt": "bmhv-bulk-census"})
fig, ax = plt.subplots(figsize=(16, 6.4))
ax.set(xlim=(0, 16), ylim=(0, 6.4))
ax.axis("off")
ink, red, blue, purple = "#183648", "#982d46", "#246893", "#70447d"

def label(x, y, s, size=14, color=ink, weight="normal"):
    ax.text(x,y,s,ha="center",va="center",fontsize=size,color=color,weight=weight,zorder=5)

def edge(a, b, kind="fermion"):
    x,y=a; u,v=b; dx=u-x; dy=v-y
    if kind == "vector":
        norm=(dx*dx+dy*dy)**.5
        n=max(1,round(norm/.14))
        pts=[(x+dx*k/140-.05*dy/norm*sin(2*pi*n*k/140),
              y+dy*k/140+.05*dx/norm*sin(2*pi*n*k/140)) for k in range(141)]
        ax.plot(*zip(*pts),color=blue,lw=1.55)
    else:
        ax.plot((x,u),(y,v),"--" if kind=="ghost" else "-",lw=1.65,
                color=purple if kind=="ghost" else ink)
def point(p,color=ink):
    ax.scatter(*p,s=38,color=color,zorder=4)

def panel(x, name):
    ax.add_patch(FancyBboxPatch((x+.12,1.57),5.03,3.87,
                    boxstyle="round,pad=.03,rounding_size=.11",
                    edgecolor="#c9d9e3",facecolor="#f7fbfe"))
    label(x+2.64,5.14,name,15,weight="bold")
def tri(x, vector_case):
    a,b,c=(x+1.03,3.70),(x+3.95,3.70),(x+2.50,2.66)
    edge(a,b,"vector"); edge(a,c)
    edge(b,c,"vector" if vector_case else "fermion")
    for p in (b,c): point(p)
    point(a,red)
    edge(a,(x+.75,4.21));label(x+.65,4.37,r"$\lambda^{\ddagger+}$")
    edge(b,(x+4.31,4.15),"vector" if vector_case else "fermion")
    label(x+4.43,4.31,r"$V_\mu$" if vector_case else r"$\lambda$")
    edge(c,(x+2.72,2.28),"fermion" if vector_case else "vector")
    label(x+2.92,2.24,r"$\lambda$" if vector_case else r"$V_\mu$")
    label(x+1.23,3.15,"hat defect",11,red)
    label(x+3.97,3.38,"three-vector" if vector_case else "gaugino–vector",10)
    label(x+2.07,2.38,"gaugino–vector",10)
    label(x+2.65,1.86,r"$+3/4$" if vector_case else r"$+1/2$",21,blue,"bold")

label(8,6.14,"BMHV bulk Ward identity: the one-loop gaugino-antifield connection",21,weight="bold")
label(8,5.77,r"$d=4-2\epsilon$; exterior fields and antifields are four-dimensional.",14)
panel(0,"Two gaugino–vector vertices"); tri(0,False)
panel(5.32,"Yang–Mills triangle"); tri(5.32,True)
panel(10.64,"Shifted ghost–gaugino contribution")
x=10.64
a,b,c,d=(x+1.10,3.60),(x+2.54,4.20),(x+3.96,3.60),(x+2.54,2.62)
edge(a,b);edge(b,c,"ghost");edge(c,d);edge(d,a)
point(a,red);point(b,purple);point(c);point(d)
edge(a,(x+.64,4.0)); label(x+.51,4.16,r"$\lambda$")
edge(c,(x+4.45,4.0)); label(x+4.53,4.17,r"$\lambda^{\ddagger+}$")
edge(d,(x+2.55,2.27),"vector");label(x+2.55,2.11,r"$V_\mu$")
label(x+1.03,3.18,r"cubic $\lambda^3$ defect",10,red)
label(x+2.54,4.63,r"$(-i\bar\xi\bar\gamma_\mu\lambda)\partial^\mu c'$",12,purple)
label(x+3.91,3.29,r"$g\lambda^\ddagger[c,\lambda]$",11)
label(x+3.74,2.62,"gaugino–vector",10)
label(x+2.65,1.83,r"$-1/4$",21,blue,"bold")
label(8,1.29,r"Hat defect (nonlinear part): $-t^2\lambda^{\ddagger+,A}(\gamma_5\xi_0)_+\,\xi_0^TC_d\gamma_5\hat\gamma^m g[\hat V_m,\lambda]_A\,.$",14,red)
label(8,.88,r"Units: $t^2g^2 C_{\mathrm{adj}}/(4\pi)^2$ times the connection in $\lambda^{\ddagger+,A}\xi_0^TC_4\bar\gamma^\mu(\nabla_\mu\lambda)_A$ ($\xi=t\xi_0$).",14)
label(8,.42,r"Connection: $1/2+3/4-1/4=1$.  Kinetic term: $1$.  The restoring bracket cancels both before sewing to the $bb$ insertion.",15,weight="bold")
fig.savefig("bmhv-bb-bulk-census.png",dpi=145,bbox_inches="tight",facecolor="white")
