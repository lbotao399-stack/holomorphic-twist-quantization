import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import numpy as np
fig,ax=plt.subplots(figsize=(13.5,8.1));fig.subplots_adjust(0,0,1,1)
ax.set(xlim=(0,13.5),ylim=(0,8.1));ax.axis('off')
red='#a8253e';blue='#21568c';ghost='#83561f';black='#152639';mute='#496077'
def txt(x,y,s,fs=13,c=black,ha='center'):
 ax.text(x,y,s,fontsize=fs,color=c,ha=ha,va='center')
def edge(a,b,kind='L'):
 a,b=np.array(a),np.array(b);v=b-a;n=np.array([-v[1],v[0]])/np.linalg.norm(v)
 t=np.linspace(0,1,300);z=a+t[:,None]*v
 if kind=='V':z+=.035*np.sin(2*np.pi*round(np.linalg.norm(v)*7)*t)[:,None]*n
 ax.plot(z[:,0],z[:,1],color={'V':blue,'c':ghost,'L':black,'A':mute}[kind],lw=1.55,ls={'c':':','A':'--'}.get(kind,'-'))
names={'M1':r'$M_1$','M2':r'$M_2$','J':r'$J$','U':r'$U$','Y':r'$Y$','R':r'$R$','B':r'$B$','X':r'$X$','Z':r'$Z$'}
outside={'M2':('V',r'$V_\mu$'),'J':('L',r'$\bar\lambda$'),'U':('V',r'$V_\mu$'),'Y':('V',r'$V_\mu$'),'R':('A',r'$\theta$'),
         'B':('A',r'$\theta$'),'Z':('V',r'$V_\mu$')}
def draw(cx,cy,nodes,edges,title):
 N=len(nodes)
 angles=np.arange(N)*(-2*np.pi/N) + (np.pi*0.96 if N!=3 else np.pi*0.94)
 dirs=np.stack([np.cos(angles),np.sin(angles)],axis=1)
 xy=np.array([cx,cy])+dirs*np.array([.85,.56])
 for i,k in enumerate(edges):edge(xy[i],xy[(i+1)%N],k)
 for i,v in enumerate(nodes):
  m=v.startswith('M'); col=red if m else black
  ax.add_patch(Circle(xy[i],.062 if m else .043,ec=col,fc='white' if m else col,lw=1.6,zorder=4))
  # Keep vertex tags on the inside; exterior fields on the end of the short stems.
  x,y=xy[i]-dirs[i]*.18
  txt(x,y,names[v],11.5,col)
  if v in outside:
   kind,label=outside[v]
   end=xy[i]+dirs[i]*.23
   edge(xy[i],end,kind)
   tx,ty=end+dirs[i]*.13
   txt(tx,ty,label,11,blue if kind=='V' else black)
 txt(cx,cy-1.13,title,15,red)
txt(.36,7.78,r'Pure $\mathcal{N}=1$ SYM: ordinary-antifield $bb$ graphs',22,ha='left')
txt(.36,7.43,r'BMHV, $g^3t^2$; $\xi=t\xi_0$; $d=4-2\epsilon$. Signed amplitudes in units $igKG$.',13,mute,ha='left')
for i,(nodes,ed,tag) in enumerate([
 (['M1','U','J','R'],'LLVV',r'R1  $+1/12$'),
 (['M1','J','R','Y'],'LVVV',r'R2  $+1/8$'),
 (['M1','J','Y','R'],'LVVV',r'R3  $0$'),
 (['M2','J','R'],'LVV',r'R4  $-1/4$'),
 (['M1','U','B','X','J'],'LLcLV',r'X2  $-1/24$'),
 (['M1','B','X','J','Y'],'LcLVV',r'XY  $-1/16$'),
 (['M1','B','Z','X','J'],'LccLV',r'XZ  $+1/48$'),
 (['M2','B','X','J'],'LcLV',r'XF  $+1/8$'),
 ]):
 draw(1.75+(i%4)*3.34,6.31 if i<4 else 3.98,nodes,ed,tag)
txt(6.16,5.00,r'Rigid $VV\theta$ subtotal $=-1/24$',16,black)
txt(6.75,2.64,r'Gauge-fixing and BRST subtotal $=+1/24$; shown: the four nonzero graphs',15,black)
ax.plot([.35,13.15],[2.37,2.37],c='#d1dae5',lw=1)
txt(.36,2.11,r'$M_j$: marked $H_f^{(1)}f^{(j)}/16$; $H_f^{(1)}=-2i e_+\Gamma^m\hat\partial_m\lambda$. $J,U$: gauge gaugino current $gV\lambda^TC_d\gamma\lambda/2$.',12.5,ha='left')
txt(.36,1.74,r'$R$: rigid $-g C(S^{\mu\nu}\xi)_-V_\mu V_\nu\theta$; $Y$: $g C(\partial_M V_N)V_M V_N$; $B$: BRST $gC c\lambda\theta$.',12.5,ha='left')
txt(.36,1.37,r'$X$: $+i(\partial_M c^\prime)\bar\xi\gamma^M\lambda$; $Z$: $+g C(\partial_M c^\prime)V_M c$. Wavy: vector; black: gaugino; dotted brown: ghost.',12.5,ha='left')
txt(.36,1.00,r'$\theta=\lambda^{\ddagger-}$; $K=g^2 C_{\mathrm{adj}}/(4\pi)^2$; $G=\theta_A C^A{}_{DF} V^D_{+\dot a}\bar\lambda^{\dot a F}$. Two source markings included.',12.5,ha='left')
txt(.36,.64,r'$C$: structure constants; $C_d$: charge conjugation; $C_{\rm adj}$: adjoint Casimir; $S^{MN}=-i[\gamma^M,\gamma^N]/4$.',12,ha='left')
txt(.36,.28,r'Ordinary-antifield subtotal $=0$. With both source-antifield triangles: $-5igKG/8$ in this projection.',13,red,ha='left')
fig.savefig('bmhv-bb-g3-ordinary.png',dpi=170,facecolor='white')
