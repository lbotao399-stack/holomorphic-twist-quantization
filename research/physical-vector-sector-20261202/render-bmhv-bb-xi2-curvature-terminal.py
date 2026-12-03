import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle
fig,ax=plt.subplots(figsize=(11,6.7))
fig.subplots_adjust(0,0,1,1)
ax.set(xlim=(0,11),ylim=(0,6.7));ax.axis('off')
red='#ab253e'; blue='#1b5794'; black='#172538'; mute='#435468'
def text(x,y,s,fs=13,c=black,ha='center'):
 ax.text(x,y,s,fontsize=fs,color=c,ha=ha,va='center')
def edge(a,b,c=black,ls='-',wave=False):
 a,b=np.array(a),np.array(b);v=b-a;u=v/np.linalg.norm(v);n=np.array([-u[1],u[0]])
 t=np.linspace(0,1,450);z=a+t[:,None]*v
 if wave:z+=.053*np.sin(2*np.pi*round(np.linalg.norm(v)*6)*t)[:,None]*n
 ax.plot(z[:,0],z[:,1],ls=ls,color=c,lw=1.9)
def dot(point,mark=False):
 ax.add_patch(Circle(point,.087 if mark else .06,ec=red if mark else black,fc='white' if mark else black,lw=2,zorder=4))
M=(2,4.1);C=(5.0,5.2);J=(6.25,3.7)
edge(M,C,blue,wave=True);edge(C,J,blue,wave=True);edge(M,J)
edge(C,(5.17,5.62),mute,'--');edge(J,(6.92,3.36))
for z in (M,C,J):dot(z,z==M)
text(.36,6.31,r'Pure $\mathcal{N}=1$ SYM: the missing BMHV $bb$ triangle',22,ha='left')
text(.36,5.96,r'Order $g^2t^2$, with $\xi=t\xi_0$, $d=4-2\epsilon$, $\rho=p+q$. All vertices shown in the shifted BV action.',13,mute,ha='left')
text(1.75,4.4,r'$H_f^{(1)}f^{(1)}$',15,red,ha='right')
text(3.48,4.89,r'$V_\mu(\rho-k)$',13,blue)
text(5.93,4.55,r'$V_\nu(q-k)$',13,blue,ha='left')
text(4.05,3.65,r'$\lambda(k)$',13)
text(4.78,5.27,r'$R_{VV\theta}$',15,ha='right')
text(5.56,5.59,r'$\theta(p)$',14)
text(6.64,3.96,r'$J_{V\lambda\lambda}$',15,ha='left')
text(7.03,3.31,r'$\bar\lambda(q)$',14,ha='left')
text(9.12,5.12,r'$\mathcal{A}_{\mathrm{curv}}=+\frac{iK}{6}\,\theta(p)E(2p+q;\bar\lambda)$',15,red)
text(9.08,4.57,r'$\mathcal{A}_{\mathrm{mix}}=+\frac{iK}{12}\,\theta(p)E(p+2q;\bar\lambda)$',14)
text(9.08,4.13,"Mixing sign corrected: order the antighost first.",11.5,mute)
text(8.86,2.99,r'Bare sum: $iK(5A-2B)/12$.',13.5,red)
ax.plot([.36,10.64],[2.82,2.82],c='#d1dae5',lw=1)
text(.36,2.49,r'Mark: $H_f^{(1)}=-2i e_+\Gamma^m\hat\partial_m\lambda$; $f^{(1)}$ is the linear barred $f_{++}$.',13,ha='left')
text(.36,2.06,r'$R_{VV\theta}=-g C_{DAB}(S^{\mu\nu}\xi)_-V_\mu^A V_\nu^B\theta_D$ (rigid SUSY antifield vertex).',13,ha='left')
text(.36,1.63,r'$J_{V\lambda\lambda}=\frac{g}{2} C_{ABF} V_\nu^B\lambda^{AT} C_d\bar\gamma^\nu\lambda^F$ (gaugino current).',13,ha='left')
text(.36,1.20,r'$K=g^2 C_{\mathrm{adj}}/(4\pi)^2,\quad S^{\mu\nu}=-i[\bar\gamma^\mu,\bar\gamma^\nu]/4,\quad \theta=\lambda^{\ddagger-},\quad E(r;\bar\lambda)=i r_{+\dot a}\bar\lambda^{\dot a}$.',13,ha='left')
text(.36,.75,r'$A=(\partial_{+\dot a}\theta)\bar\lambda^{\dot a}$; $B=\theta\partial_{+\dot a}\bar\lambda^{\dot a}$; $C_d$: charge conjugation; $e_+$: chiral projector.',12.5,ha='left')
text(.36,.33,r'Colour structure $C_{DAB}$; $C_{\mathrm{adj}}$: adjoint Casimir; $\Gamma^m$: hat Clifford matrix. Amplitudes include both markings.',12,mute,ha='left')
fig.savefig('bmhv-bb-xi2-curvature-terminal.png',dpi=175,facecolor='white')
