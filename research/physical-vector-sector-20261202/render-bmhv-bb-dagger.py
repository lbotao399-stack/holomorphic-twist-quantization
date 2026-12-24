import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import numpy as np

fig,ax=plt.subplots(figsize=(13,8.5));fig.subplots_adjust(0,0,1,1)
ax.set(xlim=(0,13),ylim=(0,8.5));ax.axis('off')
red='#a92542'; blue='#25629c'; black='#182538'; grey='#52677a'; purple='#834691'
def txt(x,y,s,fs=13,c=black,ha='center'):
    ax.text(x,y,s,fontsize=fs,color=c,ha=ha,va='center')
def line(a,b,k):
    a,b=np.array(a),np.array(b);v=b-a;n=np.array([-v[1],v[0]])/np.linalg.norm(v)
    t=np.linspace(0,1,300); z=a+t[:,None]*v
    if k=='V': z+=.043*np.sin(2*np.pi*round(np.linalg.norm(v)*6)*t)[:,None]*n
    ax.plot(z[:,0],z[:,1],color={'V':blue,'L':black,'A':grey,'G':purple}[k],
            lw=1.6,ls={'A':'--','G':':'}.get(k,'-'))
def box(cx,cy,nodes,edges,code,loc,which):
    xy=np.array([[-.84,.42],[.84,.42],[.84,-.42],[-.84,-.42]])+[cx,cy]
    for i,k in enumerate(edges): line(xy[i],xy[(i+1)%4],k)
    j=0
    for i,s in enumerate(nodes):
        z=xy[i]; sx=1 if i in [1,2] else -1; sy=1 if i<2 else -1
        emph=s in ('M','S','B_D','B_3')
        ax.add_patch(Circle(z,.059,facecolor='white' if emph else black,
                            edgecolor=red if emph else black,lw=1.6,zorder=5))
        txt(z[0]-.22*sx,z[1]-.19*sy,'$'+s+'$',12,red if emph else black)
        ext=None
        if s=='J' or s=='B_3':
            j+=1; ext=('L',fr'$\lambda_+(p_{j})$')
        if s in ('U','B_D'): ext=('A',r'$D^\ddagger(q)$')
        if ext:
            end=z+[sx*.37,0]; line(z,end,ext[0]); txt(end[0]+sx*.08,end[1],ext[1],10,ha='left' if sx>0 else 'right')
        if s in ('M','U','B_D','B_3'):
            end=z+[0,sy*.24];line(z,end,'G')
            txt(end[0]+.11,end[1]+sy*.025,r'$\xi,\xi$' if s=='B_D' else r'$\xi$',10,purple,ha='left')
        if s=='S':
            ax.plot([z[0],z[0]],[z[1],z[1]+sy*.2],c=red,lw=1.1)
            txt(z[0]+.10,z[1]+sy*.22,r'$O_b$',10,red,ha='left')
    txt(cx,cy-1.01,code,14,red)
    txt(cx,cy-1.27,loc,11,grey)
txt(.3,8.13,r'Pure $\mathcal{N}=1$ SYM: auxiliary antifield and two chiral gauginos',21,ha='left')
txt(.3,7.75,r'$s_1(bb)$, order $g^3t^2$, BMHV $d=4-2\epsilon$, $\xi=t\xi_0$. Physical external momenta; all amplitudes shown are amputated.',13,grey,ha='left')
box(2.2,6.73,['M','J','J','U'],'VLVL',r'$\mathcal{A}_{M,VV}=0$','Both currents on the vector-starting path','')
box(6.5,6.73,['M','J','J','U'],'LVLV',r'$\mathcal{A}_{M,LL}=0$','Both currents on the fermion-starting path','')
box(10.8,6.73,['M','J','U','J'],'VLVL',r'$\mathcal{A}_{M,VL}=0$','One current on each path','')
box(3.8,4.27,['S','J','B_D','J'],'VLLV',r'$\mathcal{A}_{B_D}=0$',r'Quadratic-ghost bulk defect; barred and hatted parts','')
box(9.2,4.27,['S','J','B_3','U'],'VLLV',r'$\mathcal{A}_{B_3+U}=0$',r'Linear-ghost Fierz defect with rigid auxiliary vertex','')
ax.plot([.3,12.7],[2.76,2.76],c='#cdd8e4',lw=1)
txt(.3,2.48,r'$M$: mark $(s_d-s_0)O_b$ with one linear curvature and $-2i\Gamma^m\hat\partial_m\lambda_+$ from the other factor.',12,ha='left')
txt(.3,2.13,r'$S$: unvaried source $O_b|_{t=0}$ with two linear curvatures.   $J$: the current $g C\,\bar\lambda\gamma^M V_M\lambda/2$.',12,ha='left')
txt(.3,1.78,r'$U$: $g C D^\ddagger V_M(\bar\xi\gamma_5\gamma^M\lambda)$.   $B_D$: $-ig C D^\ddagger(\bar\xi\gamma_5\gamma^M\lambda)(\bar\xi\gamma_M\lambda)$.',12,ha='left')
txt(.3,1.43,r'$B_3$: $-ig C(\bar\lambda\gamma^M\lambda)(\bar\xi\gamma_M\lambda)/2$.   $C$: structure constants.   $\Gamma^m$: hat-space Clifford generator.',12,ha='left')
txt(.3,1.02,'Wavy: gauge vector. Solid: Majorana gaugino. Dashed gray: external antifield. Dotted purple: rigid ghost, not a propagator.',11.7,grey,ha='left')
txt(.3,.55,r'All five zeros are numerator identities, with no $1/\epsilon$ residue or finite term.',14,red,ha='left')
fig.savefig('bmhv-bb-Ddagger-lambda-plus.png',dpi=175,facecolor='white')
