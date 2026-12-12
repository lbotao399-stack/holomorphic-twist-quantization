import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle
fig,ax=plt.subplots(figsize=(11,6.25));fig.subplots_adjust(0,0,1,1)
ax.set(xlim=(0,11),ylim=(0,6.25));ax.axis('off')
red='#ab253e';blue='#1b5794';black='#172538';muted='#435468';hat='#8e4a97'
def txt(x,y,s,fs=13,c=black,ha='center'):
 ax.text(x,y,s,fontsize=fs,color=c,ha=ha,va='center')
def line(a,b,c=black,ls='-',wave=False):
 a,b=np.array(a),np.array(b);v=b-a;u=v/np.linalg.norm(v);n=np.array([-u[1],u[0]])
 t=np.linspace(0,1,400);p=a+t[:,None]*v
 if wave:p+=.054*np.sin(2*np.pi*round(np.linalg.norm(v)*6)*t)[:,None]*n
 ax.plot(p[:,0],p[:,1],ls=ls,color=c,lw=1.8)
def dot(point,mark=False):
 ax.add_patch(Circle(point,.087 if mark else .064,fc='white' if mark else black,ec=red if mark else black,lw=2,zorder=4))
def panel(x,gg):
 M=(x-1.43,3.27);B=(x,4.65);J=(x+1.41,3.27)
 line(M,B,black if gg else hat,wave=not gg);line(B,J,black if gg else blue,wave=not gg)
 line(M,J,hat if gg else black,wave=gg)
 line(M,(M[0]-.5,2.91),muted,'--');line(J,(J[0]+.43,2.92));line(B,(B[0]+.4,5.03),blue,wave=True)
 for P in (M,B,J):dot(P,P==M)
 txt(M[0]-.23,3.67,r'$\mathcal{M}_\theta$',15,red)
 txt(B[0]-.32,4.92,r'$J_{V\lambda\lambda}$' if gg else r'$Y_{3V}$',14)
 txt(J[0]+.60,3.72,r'$J_{V\lambda\lambda}$',14)
 txt(M[0]-.58,2.78,r'$\theta$',14)
 txt(J[0]+.57,2.79,r'$\bar\lambda$',14)
 txt(B[0]+.57,5.12,r'$V_\mu$',14,blue)
 txt(x-1.0,4.16,r'$\lambda$' if gg else r'$\hat V$',13,black if gg else hat)
 txt(x+1.08,4.16,r'$\lambda$' if gg else r'$V\;\mathrm{or}\;\hat V$',12,black if gg else blue)
 txt(x,3.49,r'$\hat V$' if gg else r'$\lambda$',13,hat if gg else black)
 txt(x,2.34,r'$\mathcal{A}_{\rm S1}=-\frac{1}{4}\,igKG$' if gg else r'$\mathcal{A}_{\rm S2}=-\frac{3}{8}\,igKG$',15,red)
txt(.35,5.93,r'Pure $\mathcal{N}=1$ SYM: BMHV $bb$ source-antifield triangles',22,ha='left')
txt(.35,5.53,r'$g^3t^2$, $\xi=t\xi_0$, $d=4-2\epsilon$. External $\theta$ is on the source, not at an ordinary action vertex.',13,muted,ha='left')
panel(2.57,True);panel(8.02,False)
ax.plot([.35,10.65],[2.02,2.02],c='#d1dae5',lw=1)
txt(.35,1.76,r'Marked insertion: $\mathcal{M}_\theta=H_f^{\rm conn}(2i\theta)/16$, $H_{f,A}^{\rm conn}=-2ig C_{ABC}\hat V_m^B e_+\Gamma^m\lambda^C$.',12.5,ha='left')
txt(.35,1.38,r'$J_{V\lambda\lambda}=(g/2)C_{ABC}V^B_M\lambda^{AT}C_d\gamma^M\lambda^C$; $Y_{3V}=g C_{ABC}(\partial_M V_N^A)V_M^BV_N^C$.',12.5,ha='left')
txt(.35,.99,r'$\theta=\lambda^{\ddagger-}$; $K=g^2C_{\rm adj}/(4\pi)^2$; $G=\theta_A C^A{}_{DF}V_{+\dot a}^D\bar\lambda^{\dot a F}$; $C_{\rm adj}$ is the adjoint Casimir.',12.5,ha='left')
txt(.35,.60,r'$C_d$: charge conjugation; $e_+$: chiral projector; $\Gamma^m$: hat Clifford matrix. Purple: hatted vector.',12,ha='left')
txt(.35,.24,r'Both markings included. Spectator subtotal $=-5igKG/8$; ordinary-antifield diagrams are not included.',12.5,red,ha='left')
fig.savefig('bmhv-bb-g3-spectators.png',dpi=175,facecolor='white')
