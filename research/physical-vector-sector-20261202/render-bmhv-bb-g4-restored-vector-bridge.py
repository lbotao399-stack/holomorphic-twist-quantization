import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle, FancyBboxPatch
plt.rcParams["mathtext.fontset"]="stix"
plt.rcParams["font.family"]="DejaVu Serif"
fig, ax=plt.subplots(figsize=(14,6))
fig.patch.set_facecolor("#ffffff")
ax.set(xlim=(0,14),ylim=(0,6))
ax.axis("off")
ink="#17354b"; blue="#215f91"; red="#982d46"
def t(x,y,s,sz=13,ha="center",color=ink,weight="normal"):
    ax.text(x,y,s,fontsize=sz,ha=ha,va="center",color=color,weight=weight,zorder=6)
def line(a,b,style="-",color=ink,w=1.8):
    ax.plot([a[0],b[0]],[a[1],b[1]],style,color=color,lw=w,zorder=2)
def dot(p,color=ink):
    ax.add_patch(Circle(p,.065,color=color,zorder=4))
def source(x,y):
    ax.add_patch(Rectangle((x-.17,y-.11),.34,.22,facecolor=blue,edgecolor=blue,zorder=4))
    t(x,y,r"$bb$",10,color="white")
for x in (.18,7.12):
    ax.add_patch(FancyBboxPatch((x,1.11),6.70,3.97,boxstyle="round,pad=.03,rounding_size=.1",
             facecolor="#f7fbfe",edgecolor="#cadae8"))
t(7,5.64,"BMHV: one-loop bulk box and its restoring bridge",21,weight="bold")
t(7,5.28,r"$d=4-2\epsilon$; all external momenta and polarizations are four-dimensional.",12)
t(3.52,4.81,r"$g^4$ bulk defect box",16,weight="bold")
t(10.48,4.81,r"$g^4$ restoring tree",16,weight="bold")
# Left square; fermion propagators run along all four sides.
points=[(1.70,3.20),(2.58,4.04),(3.48,3.20),(2.58,2.37)]
for i,a in enumerate(points): line(a,points[(i+1)%4])
for a in points[1:]: dot(a)
dot(points[0],red)
line(points[0],(.84,3.20));t(.81,3.20,r"$\lambda(k)$",12,"right")
line(points[1],(2.58,4.39));t(2.58,4.50,r"$V(p_1)$",12)
line(points[3],(2.58,2.00));t(2.58,1.86,r"$V(p_2)$",12)
line(points[2],(5.27,3.20),color=blue)
t(4.38,3.39,r"$\delta_{\mu\nu}/q^2$",12,color=blue)
source(5.29,3.20);line((5.46,3.20),(6.23,3.20))
t(6.30,3.20,r"$V(r)$",12,"left")
t(1.32,2.60,r"$\left.\frac{1}{2}\{S_d,S_d\}_d\right|_{\xi\lambda^3}$",12,color=red)
t(3.52,1.42,r"$+\frac{2g^2 C_{\rm adj}}{3(4\pi)^2}\,\delta_\xi\left[\frac{1}{4}\int\kappa(F_{\mu\nu},F_{\mu\nu})\right]_{\rm quartic}$".replace("\n",""),16)
# Right tree from variation of F^2.
bulk=(9.04,3.20);dot(bulk,red)
for b in [(8.05,3.20),(8.67,4.19),(8.67,2.22)]:line(bulk,b)
t(8.01,3.22,r"$\lambda(k)$",12,"right")
t(8.67,4.34,r"$V(p_1)$",12)
t(8.67,2.05,r"$V(p_2)$",12)
line(bulk,(12.04,3.20),color=blue)
t(10.54,3.41,r"$\delta_{\mu\nu}/q^2$",12,color=blue)
t(9.28,2.73,r"$\{S,\delta S_1\}$",13,color=red)
source(12.04,3.20);line((12.21,3.20),(13.02,3.20))
t(13.07,3.20,r"$V(r)$",12,"left")
t(10.48,1.42,r"$-\frac{2g^2 C_{\rm adj}}{3(4\pi)^2}\,\delta_\xi\left[\frac{1}{4}\int\kappa(F_{\mu\nu},F_{\mu\nu})\right]_{\rm quartic}$".replace("\n",""),16)
t(7,.82,r"$bb=\kappa(f_{++}+2it\lambda^{\ddagger-},\,f_{++}+2it\lambda^{\ddagger-})/16$"
   r"$\qquad$ Unmarked box vertices: ordinary gaugino–vector interactions.",12)
t(7,.39,r"Box amplitude sums all six vector orders. The common $bb$ sewing gives zero in the sum for independent source momentum $r$.",13,weight="bold")
fig.savefig("bmhv-bb-g4-restored-vector-bridge.png",dpi=160,bbox_inches="tight",facecolor=fig.get_facecolor())
fig.savefig("bmhv-bb-g4-restored-vector-bridge.svg",bbox_inches="tight",facecolor=fig.get_facecolor())
