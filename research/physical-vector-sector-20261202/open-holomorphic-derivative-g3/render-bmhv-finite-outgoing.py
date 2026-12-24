import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import numpy as np

fig,ax=plt.subplots(figsize=(13.2,6.3))
fig.subplots_adjust(0,0,1,1)
ax.set(xlim=(0,13.2),ylim=(0,6.3))
ax.axis("off")
ink,blue,red,grey="#182637","#2d669f","#a52b47","#536b7e"
def put(x,y,s,size=13,c=ink):
    ax.text(x,y,s,fontsize=size,color=c,ha="left",va="center")
def edge(a,b,k):
    a,b=np.array(a),np.array(b)
    d=b-a
    t=np.linspace(0,1,230)
    z=a+t[:,None]*d
    if k=="V":
        n=np.array([-d[1],d[0]])/np.linalg.norm(d)
        z+=.044*np.sin(2*np.pi*round(7*np.linalg.norm(d))*t)[:,None]*n
    ax.plot(*z.T,c=blue if k=="V" else red if k=="xi" else ink,lw=1.8,ls="--" if k=="xi" else "-")
def drawing(x):
    a=(x+1.0,3.98)
    edge(a,(x+.26,4.40),"xi")
    edge(a,(x+2.47,4.50),"L")
    edge(a,(x+2.64,3.97),"V")
    edge(a,(x+2.47,3.44),"V")
    put(x+.09,4.52,r"$t$",13,red)
    put(x+2.55,4.54,r"$\bar\lambda^{C}_{\dot1}$")
    put(x+2.73,3.97,r"$V^D_{+\dot1}(p_1)$")
    put(x+2.55,3.38,r"$V^E_{+\dot1}(p_2)$")
    ax.add_patch(Circle(a,.078,ec=red,fc="white",lw=1.8,zorder=5))
put(.36,5.95,"One-loop BMHV: a finite outgoing subtraction",24)
put(.36,5.51,r"Relative derivative on the two open source sites; $d=4-2\epsilon$. This is a change of outgoing convention.",13,grey)
put(.54,4.98,"Classical outgoing operator",17)
put(6.65,4.98,"Finite renormalization of that operator",17)
drawing(.76);drawing(6.97)
put(.58,2.96,r"$\frac{tg}{2}(C_{Ac d}\delta_{Be}-C_{Bc d}\delta_{Ae})$",14,red)
put(.58,2.56,r"$\times\ \bar\lambda^c_{\dot1}f^d_{++} f^e_{++}$",14,red)
put(.58,1.95,r"Tree coefficient at $A=1,B=2,C=D=E=3$: $0$.",12)
put(6.66,2.96,r"$-\frac{4g^2}{(4\pi)^2}\left(C_{cCu}C_{dDu}\delta_{eE}+C_{cCu}\delta_{dD}C_{eEu}\right)$",13.8,red)
put(6.66,2.56,r"acts on the three color slots of the operator at left.",12.3)
put(6.66,1.95,r"Finite outgoing coefficient at the same colors: $+8g^3/(4\pi)^2$.",12)
ax.plot([.35,12.84],[1.57,1.57],c="#d2deea",lw=1)
put(.38,1.24,r"Coefficients refer to $\bar\lambda^3_{\dot1} V^3_{+\dot1}(p_1) V^3_{+\dot1}(p_2) (p_1)_{+\dot2} (p_2)_{+\dot2}$ and the chosen chiral ghost.",12,grey)
put(.38,.84,r"The outgoing insertion is subtracted in the Ward extraction. It cancels the bare $+8g^3/(4\pi)^2$ in this convention.",12)
put(.38,.43,r"These are local insertion trees. No value is assigned here to the finite matching in the specified minimal scheme.",12,grey)
fig.savefig("bmhv-finite-outgoing.png",dpi=165,facecolor="white")
