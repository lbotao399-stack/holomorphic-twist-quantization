#!/usr/bin/env python3
"""Article-style topology examples; values are full indicated families."""
from argparse import ArgumentParser
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch
import numpy as np

H=Path(__file__).resolve().parent
wave=SourceFileLoader('style',str(H/'render-open-derivative-g5-ordinary-vector-hexagon.py')).load_module().wave
dark='#15283a'; blue='#184e79'; gray='#4b6073'; line='#b9c4cd'
def dot(ax,p,src=False):
    ax.add_patch(Circle(p,.075 if src else .055,facecolor=blue if src else dark,edgecolor='white',lw=.45,zorder=7))
def leg(ax,a,b,label,kind='vector',offset=(0,0),ha='center'):
    if kind=='vector':wave(ax,a,b,waves=4,amplitude=.048)
    else:ax.plot(*np.stack((a,b)).T,color=dark,lw=1.2,ls='--' if kind=='antifield' else '-')
    ax.text(b[0]+offset[0],b[1]+offset[1],label,fontsize=13,ha=ha,va='center',color=dark)
def majorana(ax,a,b):
    a,b=np.array(a),np.array(b)
    ax.plot(*np.stack((a,b)).T,color=dark,lw=1.3)
    ax.add_patch(FancyArrowPatch(a+.42*(b-a),a+.59*(b-a),color=dark,arrowstyle='-|>',mutation_scale=10,lw=.8))
def panel(ax):
    ax.set_xlim(-2.65,2.65);ax.set_ylim(-2.25,2.15);ax.set_aspect('equal');ax.axis('off')
def pentagon(ax):
    s=(-1.47,0.13); a=(-.68,1.25); b=(.82,1); c=(.94,-.78); d=(-.62,-1.18)
    wave(ax,s,a,waves=5);wave(ax,d,s,waves=6)
    for x,y in ((a,b),(b,c),(c,d)):majorana(ax,x,y)
    for t in (a,b,c,d):dot(ax,t)
    dot(ax,s,True)
    leg(ax,s,(-2.1,.17),r'$V_\mu$',offset=(-.11,.0),ha='right')
    leg(ax,a,(-.9,1.73),r'$\bar\lambda$',kind='fermion',offset=(-.14,.1),ha='right')
    leg(ax,b,(1.39,1.52),r'$V_\mu$',offset=(.12,.04),ha='left')
    leg(ax,c,(1.60,-1.10),r'$V_\mu$',offset=(.12,-.04),ha='left')
    leg(ax,d,(-.72,-1.78),r'$s_0 V_\mu\vert_{\bar\lambda}$',kind='fermion',offset=(-.08,-.15),ha='right')
    for x,y,ha in ((-.52,1.46,'left'),(.93,.78,'left'),(1.11,-.59,'left'),(-.64,-1.4,'left')):
        ax.text(x,y,r'$V\lambda\lambda$',color=gray,fontsize=11,ha=ha)
    ax.text(-2.53,.66,'order-$g$\ninsertion',color=blue,fontsize=10,ha='left')
def triangle(ax):
    s=(-1.22,.11); v=(.72,1.05); a=(.77,-.95)
    wave(ax,s,v,waves=9);wave(ax,v,a,waves=8);wave(ax,a,s,waves=8)
    for t in (v,a):dot(ax,t)
    dot(ax,s,True)
    for b,o in (((-1.72,1.03),(-.05,.13)),((-2.05,.31),(-.13,.0)),((-1.83,-.65),(-.09,-.12))):
        leg(ax,s,b,r'$V_\mu$',offset=o,ha='right')
    leg(ax,v,(1.19,1.64),r'$V_\mu$',offset=(.08,.06),ha='left')
    leg(ax,a,(1.25,-1.57),r'$\lambda^{\ddagger+}$',kind='antifield',offset=(.12,-.08),ha='left')
    ax.text(.07,.03,'insertion\n(order-$g^3$\nconnection)',color=blue,fontsize=9.5,ha='center',va='center')
    ax.text(1.03,.98,'cubic Yang–Mills',color=gray,fontsize=10.5,ha='left')
    ax.text(.91,-.95,r'rigid $\lambda^{\ddagger+}VV$ vertex',color=gray,fontsize=10.5,ha='left')
def expr(z):
    return rf'$\frac{{g^5}}{{(4\pi)^2}}\left({z.real:.8f}{z.imag:+.8f}i\right)$'
def main():
    ap=ArgumentParser()
    for f in ('pentagon','triangle','dest'):ap.add_argument(f,type=Path)
    a=ap.parse_args()
    p=json.loads(a.pentagon.read_text())
    t=json.loads(a.triangle.read_text())
    assert p['canonical_groups']==51 and p['comparisons'][-1]['absolute_difference']<4e-12
    assert t['typed_jobs']==8 and t['total']['canonical_groups']==10
    P=complex(p['literal_reduced']); T=complex(t['total']['literal_reduced'])
    plt.rcParams.update({'font.family':'DejaVu Serif','mathtext.fontset':'stix'})
    F=plt.figure(figsize=(11.6,7.15),facecolor='white')
    F.text(.055,.943,r'Explicit ordinary incoming terms at order $g^5$',color=dark,fontsize=24)
    F.text(.055,.900,r'One-loop Majorana BMHV in $\mathcal{N}=1$ SU(2) SYM  ·  fixed open-color projection',color=gray,fontsize=13)
    F.text(.055,.823,r'Insertion: $(\nabla_{+\dot 1}b)_1b_2-b_1(\nabla_{+\dot 1}b)_2$, with $b_A=-\frac{1}{4}(\bar f_{++,A}+2i\lambda_A^{\ddagger-})$',
           color=blue,fontsize=17)
    axs=[F.add_axes([.055,.28,.433,.47]),F.add_axes([.52,.28,.425,.47])]
    for ax in axs:panel(ax)
    pentagon(axs[0]);triangle(axs[1])
    F.text(.055,.746,'Two-gluino pentagons',color=dark,fontsize=16)
    F.text(.52,.746,'Rigid-plus gaugino-antifield triangles',color=dark,fontsize=16)
    for x in (.055,.52):
        F.add_artist(plt.Line2D([x,x+.42],[.278,.278],transform=F.transFigure,color=line,lw=.7))
        F.text(x,.242,'Complete indicated family',color=gray,fontsize=11)
    F.text(.055,.180,expr(P),color=blue,fontsize=17.8)
    F.text(.52,.180,expr(T),color=blue,fontsize=17.8)
    F.text(.055,.135,'51 canonical pentagons · direct check: 2.86 × 10⁻¹²',color=gray,fontsize=10.5)
    F.text(.52,.135,'10 canonical triangles · direct check: 5.34 × 10⁻¹⁵',color=gray,fontsize=10.5)
    F.text(.055,.070,r'One representative per panel; the values sum the whole indicated family. Both poles vanish. Neither value is $s_1$.',color=gray,fontsize=10.7)
    F.savefig(a.dest,dpi=210,facecolor='white')
if __name__=='__main__':main()
