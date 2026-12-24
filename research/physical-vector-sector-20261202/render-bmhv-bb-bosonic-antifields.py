import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import numpy as np
fig,ax=plt.subplots(figsize=(12,6.1));fig.subplots_adjust(0,0,1,1)
ax.set(xlim=(0,12),ylim=(0,6.1));ax.axis('off')
red='#ab253e';blue='#245d93';gold='#8e5e25';black='#172538';muted='#435468';purple='#87448f'
def txt(x,y,s,fs=13,c=black,ha='center'):
 ax.text(x,y,s,fontsize=fs,color=c,ha=ha,va='center')
def line(a,b,k='L'):
 a,b=np.array(a),np.array(b);v=b-a;n=np.array([-v[1],v[0]])/np.linalg.norm(v)
 t=np.linspace(0,1,350);z=a+t[:,None]*v
 if k in ['V','H']:z+=.04*np.sin(2*np.pi*round(np.linalg.norm(v)*6)*t)[:,None]*n
 ax.plot(z[:,0],z[:,1],color={'V':blue,'H':purple,'L':black,'c':gold,'A':muted}[k],lw=1.7,ls={'c':':','A':'--'}.get(k,'-'))
def cycle(cx,nodes,edges,exterior,lab,reason):
 cy=3.88;N=len(nodes);angles=np.pi*.96-np.arange(N)*2*np.pi/N
 dirs=np.stack([np.cos(angles),np.sin(angles)],axis=1)
 xy=np.array([cx,cy])+dirs*np.array([.94,.64])
 for i,k in enumerate(edges):line(xy[i],xy[(i+1)%N],k)
 for i,(s,z) in enumerate(zip(nodes,xy)):
  mark=i==0; color=red if mark else black
  ax.add_patch(Circle(z,.067 if mark else .052,facecolor='white' if mark else black,edgecolor=color,lw=1.8,zorder=5))
  x,y=z-dirs[i]*.20;txt(x,y,s,13,color)
 for i,k,s in exterior:
  end=xy[i]+dirs[i]*.31;line(xy[i],end,k)
  x,y=end+dirs[i]*.16;txt(x,y,s,12,blue if k=='V' else black)
 txt(cx,2.66,lab,14,red)
 txt(cx,2.36,reason,11.5,muted)
txt(.36,5.78,r'Pure $\mathcal{N}=1$ SYM: bosonic exterior $bb$ antifield rows',21,ha='left')
txt(.36,5.37,r'BMHV $d=4-2\epsilon$, rigid order $t^2$, $\xi=t\xi_0$. Representative cycles for all allowed powers of $g$.',13,muted,ha='left')
cycle(1.98,[r'$M_1$',r'$J$',r'$X$',r'$B_W$'],'LLcV',[(1,'V',r'$V_\mu$'),(3,'A',r'$W_\nu$')],r'$\mathcal{A}_{W}=0$',r'Mixing collapse leaves one $\Gamma^m$')
cycle(5.98,[r'$M_1$',r'$J$',r'$T_D$'],'LLV',[(1,'V',r'$V_\mu$'),(2,'A',r'$D^\ddagger$')],r'$\mathcal{A}_{D,\mathrm{bar}}=0$',r'Barred terminal; one hat matrix remains')
cycle(9.98,[r'$M_H$',r'$T_D$',r'$Y$'],'LHH',[(0,'V',r'$V_\alpha$'),(1,'A',r'$D^\ddagger$'),(2,'V',r'$V_\mu$')],r'$\mathcal{A}_{D,\mathrm{hat}}=0$',r'Two hat vector ends reduce to one hat matrix')
ax.plot([.36,11.65],[2.10,2.10],c='#d1dae5',lw=1)
txt(.36,1.83,r'$M_1$: $H_f^{(1)}f^{(1)}/16$, $H_f^{(1)}=-2i e_+\Gamma^m\hat\partial_m\lambda$; $M_H$: replace $H_f^{(1)}$ by $-2ig C\hat V_m e_+\Gamma^m\lambda$.',12,ha='left')
txt(.36,1.45,r'$J$: $g C V\lambda^TC_d\gamma\lambda/2$; $Y$: $g C(\partial_M V_N)V_M V_N$; $X$: $+i(\partial_M c^\prime)\bar\xi\gamma^M\lambda$.',12.5,ha='left')
txt(.36,1.07,r'$B_W$: $-g C V c W$; $W_\mu=V_\mu^\ddagger+\partial_\mu c^\prime$; $T_D$: $g C D^\ddagger V_M\bar\xi\gamma_5\gamma^M\lambda$.',12.5,ha='left')
txt(.36,.69,r'$e_+$: chiral projector; $C$: structure constants; $C_d$: charge conjugation. Purple: hat vector; dotted brown: ghost.',12,ha='left')
txt(.36,.29,r'All three zeros hold before loop integration, at arbitrary physical off-shell momenta.',13,red,ha='left')
fig.savefig('bmhv-bb-bosonic-antifields.png',dpi=175,facecolor='white')
