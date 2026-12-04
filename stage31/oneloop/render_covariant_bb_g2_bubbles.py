"""Article-style summary of the exact Stage 31 g^2 source bubbles."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

plt.rcParams.update({'font.family':'DejaVu Serif','mathtext.fontset':'cm'})
fig, axes = plt.subplots(1,3,figsize=(13.2,4.6))
fig.patch.set_facecolor('white')
ink='#20252d'; red='#b42937'; grey='#666f7b'
titles=('Unmarked source bubble','Cut adjacent to first loop leg','Cut adjacent to second loop leg')
for index,ax in enumerate(axes):
    ax.set(xlim=(-1.1,1.1),ylim=(-.85,1.03),aspect='equal')
    ax.axis('off')
    t=np.linspace(0,np.pi,200)
    ax.plot(.57*np.cos(t),.35*np.sin(t)+.06,color=ink,lw=1.8)
    ax.plot(.57*np.cos(t),-.35*np.sin(t)+.06,color=ink,lw=1.8)
    for sign in (-1,1):
        ax.plot([sign*.57,sign*.96],[.06,.20],color=grey,lw=1.5)
    ax.scatter([-.57],[.06],marker='s',s=95,facecolors='white',edgecolors=ink,lw=1.5,zorder=3)
    ax.scatter([.57],[.06],s=36,color=ink,zorder=3)
    ax.text(-.58,.53,r'$ i g\,\mathrm{tr}\!\left([V_{+\dot1},V_{+\dot2}]\,\widehat f_{\mathrm{lin}}\right)$',
            ha='center',fontsize=10,color=ink)
    ax.text(.69,.44,r'$S^{(3)}_{\mathrm{SYM,BV}}$',ha='center',fontsize=10,color=ink)
    ax.set_title(titles[index],fontsize=12,pad=6,color=ink)
    if index:
        y=.41 if index==1 else -.29
        ax.plot([-.08,.08],[y-.08,y+.08],color=red,lw=2.3)
        ax.text(0,-.62,r'$0$ (before proper-time integration)',ha='center',fontsize=11,color=red)
    else:
        ax.text(0,-.57,r'$V_1(p_1)V_1(p_2):\ -5/3$ in the stated momentum test',ha='center',fontsize=10,color=ink)
        ax.text(0,-.76,r'Free BV variation cancels all $30$ legacy log-lock terms.',ha='center',fontsize=9.3,color=ink)
fig.suptitle(r'Pure $\mathcal{N}=1$ SYM: covariant source bubbles at one loop, order $g^2$',
             fontsize=17,y=.94,color=ink)
fig.text(.5,.055,r'Physical standard gauge, both spectator choices. $p_1=(1,0,0,0)$, $p_2=(0,1,0,0)$; unmarked coefficient in $g^2\log(L/t_{\min})/(4\pi)^2$. '
         '\n'
         '\nStage 31 trace normalization; ordered matrix colors $E_{01}$ and $E_{10}$ on the exterior legs.',
         ha='center',fontsize=10,color=grey)
fig.subplots_adjust(top=.81,bottom=.14,wspace=.24)
fig.savefig(Path(__file__).with_name('covariant_bb_g2_bubbles.png'),dpi=180,bbox_inches='tight')
