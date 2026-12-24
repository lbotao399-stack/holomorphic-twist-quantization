import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import numpy as np

fig, ax = plt.subplots(figsize=(14, 17.1))
fig.subplots_adjust(0, 0, 1, 1)
ax.set(xlim=(0, 14), ylim=(-8.45, 8.65))
ax.axis("off")
ink, blue, red, grey = "#182637", "#2d669f", "#a52b47", "#536b7e"

def put(x,y,s,fs=15,c=ink,ha="left"):
    ax.text(x,y,s,fontsize=fs,color=c,ha=ha,va="center")
def edge(a,b,k):
    a,b=np.array(a),np.array(b);d=b-a
    n=np.array([-d[1],d[0]])/np.linalg.norm(d)
    t=np.linspace(0,1,240);z=a+t[:,None]*d
    if k=="V": z+=.042*np.sin(2*np.pi*round(7*np.linalg.norm(d))*t)[:,None]*n
    ax.plot(*z.T,lw=1.65,c=blue if k=="V" else red if k=="xi" else ink,ls="--" if k=="xi" else "-")
def dot(a,source=False):
    ax.add_patch(Circle(a,.067,ec=red if source else ink,fc="white" if source else ink,lw=1.55,zorder=4))
def tri(x, two_currents):
    a=(x+1.02,5.62); b=(x+2.79,6.30); c=(x+2.79,4.94)
    edge(a,b,"L");edge(a,c,"V");edge(b,c,"L" if two_currents else "V")
    edge(a,(x+.53,6.33),"xi")
    edge(a,(x+.41,5.09),"V")
    edge(b,(x+3.45,6.54),"L")
    edge(c,(x+3.45,4.72),"V")
    put(x+.35,6.48,r"$\xi$",13,red)
    put(x+.28,4.88,r"$V^D(p_1)$",13)
    put(x+3.50,6.55,r"$\bar\lambda^C(q)$",13)
    put(x+3.50,4.69,r"$V^E(p_2)$",13)
    put(x+1.82,4.87,r"$V_{+\dot1}$",11,blue,ha="center")
    dot(a,True);dot(b);dot(c)
    put(x+.19,4.15,r"$-\frac{g C_{AIJ}}{4} V^I_{+\dot1} f^{(1)}_{++,J}(-2i\Gamma^m\hat\partial_m\lambda_{+,B})$",13,red)
    put(x+.19,3.70,r"$\frac{g}{2} C_{IJK}\bar\Lambda^I\gamma^M V_M^J\Lambda^K$" + (" at both bulk vertices" if two_currents else " at the upper bulk vertex"),12.5)
    if not two_currents:
        put(x+.19,3.24,r"$-g C_{IJK}(\partial_M V_N^I)V^{MJ}V^{NK}$ at the lower bulk vertex",12.2)
    if two_currents:
        put(x+.19,2.61,r"$\frac{g^3}{2(4\pi)^2}\,C_{ADI}C_{BEJ}C_{CIJ}$",16,red)
    else:
        put(x+.19,2.61,r"$\frac{g^3}{(4\pi)^2}\left(\frac{5}{12}+\frac{1}{12}\right) C_{ADI}C_{BCJ}C_{EIJ}$",16,red)
        put(x+.19,2.16,"Barred-vector path + hatted-vector path",12,grey)
put(.36,8.21,"BMHV: the source connection can run inside the loop",25)
put(.36,7.71,r"$-\frac{1}{4}(\nabla_{+\dot1}\widehat f)_A\widehat f_B$, open $A,B$; $d=4-2\epsilon$.  One external gaugino and two external vectors.",15,grey)
put(.54,7.03,"Two gauge–gaugino currents",18)
put(7.18,7.03,"A current and a cubic gauge vertex",18)
tri(.54,True);tri(7.18,False)
ax.plot([.42,13.58],[1.84,1.84],c="#d2deea",lw=1)
put(.45,1.52,r"Coefficients shown for $\bar\lambda^C_{\dot1}(q)V^D_{+\dot1}(p_1)V^E_{+\dot1}(p_2)p_{1,+\dot2}p_{2,+\dot2}$ and the fixed chiral ghost.",13.2)
put(.45,1.08,r"The source is marked at $B$ here. Keep $D,p_1$ as spectator as drawn, then add the exchanged exterior vectors.",12.6,grey)
put(.45,.66,r"Orientation pairs are summed. The same monomial with the mark at $A$ cancels before color contraction.",12.6,grey)
put(.45,.25,r'$SU(2)$, $(A,B,C,D,E)=(1,2,3,3,3)$: the connection gives $2$ and the ordinary derivative gives $2$, in units $g^3/(4\pi)^2$. Bare cuts only.',12,grey)

ax.plot([.42,13.58],[-.05,-.05],c="#d2deea",lw=1)
put(.48,-.37,r"Ordinary derivative: the three box families in the same $SU(2)$ component",17)
cur=r"$\frac{g}{2}C_{IJK}\bar\Lambda^I\gamma^M V_M^J\Lambda^K$"
cubic=r"$-gC_{IJK}(\partial_M V_N^I)V^{MJ}V^{NK}$"
for x,n,headers in [(0.57,3,"Three currents"),(5.10,2,"Two currents, one cubic gauge vertex"),(9.64,1,"One current, two cubic gauge vertices")]:
    put(x,-.88,headers,12.4)
    a,b,c,d=(x+.60,-2.16),(x+1.25,-1.47),(x+2.20,-1.47),(x+2.85,-2.16)
    nodes=[a,b,c,d]
    edge(a,(x+.30,-1.78),"xi")
    for i,(j,k) in enumerate(zip(nodes,nodes[1:]+nodes[:1])):
        edge(j,k,"L" if i<n else "V")
    for j,vertex in enumerate((b,c,d),1):
        o=(vertex[0]+(.29 if j==3 else 0),vertex[1]+.34)
        edge(vertex,o,"L" if j==n else "V")
        put(o[0]+.03,o[1]+.095,r"$\bar\lambda^C$" if j==n else r"$V$",10.8)
        dot(vertex)
    dot(a,True)
    coeff = {3:r"\frac{1}{2}",2:r"\frac{2}{3}",1:r"\frac{5}{6}"}[n]
    put(x,-2.53,r"$"+coeff+r"\frac{g^3}{(4\pi)^2}$",14,red)
    put(x+1.12,-2.53,"both marks and both vector orderings",8.4,grey)
put(.56,-2.91,r"Black-dot insertions: "+cur+" (current);  "+cubic+" (cubic gauge).",12.3)
put(.56,-3.33,r"Source insertions: $-\frac{1}{4}\partial_{+\dot1}(-2i\Gamma^m\hat\partial_m\lambda_{+,A})f^{(1)}_{++,B}$",12.5,red)
put(.56,-3.71,r"and $-\frac{1}{4}(\partial_{+\dot1} f^{(1)}_{++,A})(-2i\Gamma^m\hat\partial_m\lambda_{+,B})$.",12.5,red)
put(.56,-4.09,r"Box sum $2$ + interior connection $2$ gives $4$ for the mixed-momentum coefficient. The pure momentum squares cancel.",12.4,grey)


ax.plot([.42,13.58],[-4.38,-4.38],c="#d2deea",lw=1)
put(.48,-4.66,"Full color tensor on the selected null momentum projection",19)
put(.48,-5.08,r"Relative source: $-\frac{1}{4}\left((\nabla_{+\dot1}\widehat f)_A\widehat f_B-\widehat f_A(\nabla_{+\dot1}\widehat f)_B\right)$;  $a=(p_1)_{+\dot2}$, $b=(p_2)_{+\dot2}$.",13)
put(.55,-5.54,"Color tensor (A, B, C, D, E are Lie-algebra elements)",13,grey)
put(8.47,-5.54,r"Momentum coefficient, in units $g^3/(4\pi)^2$",13,grey)
ax.plot([.49,13.56],[-5.78,-5.78],c="#d2deea",lw=1)
put(.55,-6.03,r"$-\langle [E,[C,[D,A]]]+[D,[C,[E,A]]],B\rangle$",16)
put(8.47,-6.03,r"$\frac{5}{3}\,ab-\frac{1}{6}(a^2+b^2)$",16,red)
put(.55,-6.56,r"$-\langle [E,[D,[C,A]]]+[C,[D,[E,A]]],B\rangle$",16)
put(8.47,-6.56,r"$\frac{7}{6}\,ab-\frac{1}{6}a^2+\frac{1}{3}b^2$",16,red)
put(.55,-7.09,r"$-\langle [D,[E,[C,A]]]+[C,[E,[D,A]]],B\rangle$",16)
put(8.47,-7.09,r"$\frac{7}{6}\,ab+\frac{1}{3}a^2-\frac{1}{6}b^2$",16,red)
ax.plot([.49,13.56],[-7.38,-7.38],c="#d2deea",lw=1)
put(.55,-7.72,r"$SU(2)$, $(A,B,C,D,E)=(1,2,1,1,3)$: $(-a^2/3+17ab/6+b^2/6)g^3/(4\pi)^2$.  The commuting check gives $8ab\,g^3/(4\pi)^2$.",12.6)
put(.55,-8.11,"Projection uses the pinned direct-composite Ward prescription, not independent renormalization of source partners.",12.15,grey)

fig.savefig("bmhv-derivative-open-color.png",dpi=160,facecolor="white")
