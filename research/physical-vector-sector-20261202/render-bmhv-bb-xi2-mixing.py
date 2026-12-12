import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle
fig,ax=plt.subplots(figsize=(11,7.2))
fig.subplots_adjust(0,0,1,1)
ax.set(xlim=(0,11),ylim=(0,7.2));ax.axis('off')
red='#ab253e'; blue='#1b5794'; black='#172538'; gold='#8e5e25'; mute='#435468'
def txt(x,y,s,size=13,c=black,ha='center'):
 ax.text(x,y,s,fontsize=size,color=c,ha=ha,va='center')
def line(a,b,c=black,ls='-',lw=1.7,wavy=False):
 a,b=np.array(a),np.array(b);v=b-a;u=v/np.linalg.norm(v);n=np.array([-u[1],u[0]])
 t=np.linspace(0,1,500); path=a+t[:,None]*v
 if wavy: path+=.054*np.sin(2*np.pi*max(3,round(np.linalg.norm(v)*6))*t)[:,None]*n
 ax.plot(path[:,0],path[:,1],ls=ls,color=c,lw=lw)
def dot(x,y,mark=False):
 ax.add_patch(Circle((x,y),.088 if mark else .064,ec=red if mark else black,fc='white' if mark else black,lw=2,zorder=4))
def panel(cx,live):
 M=(cx-1.42,5.13); J=(cx+1.42,5.13); B=(cx-1.42,3.64); X=(cx+1.42,3.64)
 if not live: B,X=X,B
 line(M,J,blue,wavy=True);line(M,B if live else X);line(B,X,gold,':',2);line(X if live else B,J)
 for point in (M,J,B,X): dot(*point,mark=point==M)
 line(J,(J[0]+.48,J[1]+.36));line(B,(B[0],B[1]-.44),mute,'--')
 txt(M[0]-.28,M[1]+.36,r'$H_f^{(1)} f^{(1)}$',14,red,ha='left')
 txt(J[0]-.22,J[1]+.36,r'$J_{V\lambda\lambda}$',13,ha='right')
 txt(J[0]+.47,J[1]+.51,r'$\bar\lambda(q)$',13)
 txt(B[0],B[1]-.65,r'$\theta(p)$',13)
 txt(B[0]+(.27 if live else -.27),B[1]+.31,r'$B_{c\lambda\theta}$',13,ha='left' if live else 'right')
 txt(X[0]-(.27 if live else -.27),X[1]+.31,r'$M_{c^\prime\lambda}$',13,ha='right' if live else 'left')
 txt(cx,5.36,r'$V(\rho-k)$',12,blue)
 txt(cx,3.43,r'$c(k-p)\leftrightarrow c^\prime(p-k)$' if live else r'$c(-k)\leftrightarrow c^\prime(k)$',11,gold)
 txt(J[0]+.10,4.53,r'$\lambda(k-p)$',12,ha='left')
 txt(cx-1.53,4.53,r'$\lambda(k)$',12,ha='right')
 txt(cx-1.85,6.04,'(a) Surviving cycle' if live else '(b) Vanishing cycle',15,ha='left')
 txt(cx,2.59,r'$\mathcal{A}_{\mathrm{mix}}=-\frac{i g^2 C_{\mathrm{adj}}}{12(4\pi)^2}\,\theta(p)E(p+2q;\bar\lambda(q))$' if live
     else r'$\mathcal{A}_{\mathrm{adjacent}}=0\quad$ (rank-one hat contraction)',13,red)
txt(.4,6.7,r'Pure $\mathcal{N}=1$ SYM: BMHV $bb$ insertion, one mixing vertex',21,ha='left')
txt(.4,6.36,r'Order $t^2g^2$; $\xi=t\xi_0$; $d=4-2\epsilon$; $\rho=p+q$. Signed amplitudes include both source markings.',13,mute,ha='left')
panel(2.72,True);panel(8.02,False)
ax.plot([.4,10.6],[2.26,2.26],c='#d1dae5',lw=1)
txt(.4,1.98,r'Marked source (red): $H_f^{(1)}=-2i\,e_+\Gamma^m\hat\partial_m\lambda$; $f^{(1)}$ is the linear barred $f_{++}$.',13,ha='left')
txt(.4,1.59,r'$B_{c\lambda\theta}=g C_{ABC}c^B\lambda^C\theta^A$ (BRST); $M_{c^\prime\lambda}=-i(\partial_M c^\prime)\bar\xi\gamma^M\lambda$ (gauge fixing).',13,ha='left')
txt(.4,1.20,r'$J_{V\lambda\lambda}=\frac{g}{2}C_{ABC} V_\mu^B\lambda^{AT}C_d\bar\gamma^\mu\lambda^C$ (ordinary gauge current); $\theta=\lambda^{\ddagger-}$.',13,ha='left')
txt(.4,.81,r'$C_{\mathrm{adj}}$: adjoint Casimir; $C_d$: charge conjugation; $e_+$: $\lambda_+$ projector; $\Gamma^m$: hat Clifford matrix.',12,ha='left')
txt(.4,.42,r'$E(r;\bar\lambda(q))=i r_{+\dot a}\bar\lambda^{\dot a}(q)$. Barred vector in blue, gaugino in black, ghost in dotted brown.',12,mute,ha='left')
fig.savefig('bmhv-bb-xi2-mixing.png',dpi=175,facecolor='white')
