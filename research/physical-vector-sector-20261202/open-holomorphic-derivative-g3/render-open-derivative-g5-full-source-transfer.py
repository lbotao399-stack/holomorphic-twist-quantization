#!/usr/bin/env python3
"""Draw the final pair contributing to genuine insertion-transfer cancellation."""
from argparse import ArgumentParser
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import sympy as S

H=Path(__file__).resolve().parent
A=SourceFileLoader('panel',str(H/'render-open-derivative-g5-incoming-pentagon-triangle.py')).load_module()

def diagram(fig,rect,kind):
    ax=fig.add_axes(rect);ax.set(xlim=(-3.05,3.05),ylim=(-2.02,2.02));ax.axis('off');ax.set_aspect('equal')
    if kind=='gluino':
        points=[(-1.26,0),(-.66,1.02),(.68,1.02),(1.26,0),(.03,-1.1)]
        edges='VVLLV'
        verts=[(-1.47,.20,'insertion'),(-1.62,.87,r'$VVV$'),(.31,.70,r'$\bar\lambda V\lambda$'),
               (.70,.26,r'$\bar\lambda V\lambda$'),(-.65,-.91,r'$\bar\lambda V\lambda$')]
        A.leg(ax,points[1],(-1.18,1.57),r'$V_{\mu_1}$',offset=(-.17,.12),ha='right')
        A.leg(ax,points[2],(1.38,1.58),r'$\bar\lambda$',kind='fermion',offset=(.16,.12),ha='left')
        A.leg(ax,points[3],(2.22,0),r'$V_{\mu_3}$',offset=(.14,.14),ha='left')
        branch=(.52,-1.48)
        ax.plot(*zip(points[4],branch),ls=':',lw=1.4,c=A.blue)
        A.leg(ax,branch,(1.26,-1.25),r'$V_{\mu_2}$',offset=(.12,.12),ha='left')
        A.leg(ax,branch,(1.26,-1.78),r'$V_{\mu_4}$',offset=(.12,-.03),ha='left')
        ax.text(-2.52,-1.67,r'Quadratic curvature in $s_0\lambda$',c=A.blue,fontsize=10,va='center')
    else:
        points=[(-1.25,0),(-.66,1.02),(.60,1.02),(1.30,0),(.54,-1.05),(-.66,-1.05)]
        edges='VVccLV'
        verts=[(-1.46,.20,'insertion'),(-1.62,.87,r'$VVV$'),(.18,.73,r'$V^\ddagger V c$'),
               (1.43,.33,r'$\bar c V c$'),(.23,-.72,r'rigid $\bar c\lambda$'),(-1.62,-.86,r'$\bar\lambda V\lambda$')]
        A.leg(ax,points[1],(-1.18,1.57),r'$V_{\mu_1}$',offset=(-.17,.12),ha='right')
        A.leg(ax,points[3],(2.12,-.08),r'$V_{\mu_3}$',offset=(.15,-.08),ha='left')
        A.leg(ax,points[5],(-1.23,-1.67),r'$\bar\lambda$',kind='fermion',offset=(-.17,-.07),ha='right')
        branch=(1.21,1.37)
        ax.plot(*zip(points[2],branch),ls=':',lw=1.4,c=A.blue)
        A.leg(ax,branch,(1.91,1.63),r'$V_{\mu_2}$',offset=(.12,.04),ha='left')
        A.leg(ax,branch,(1.99,1.13),r'$V_{\mu_4}$',offset=(.12,.00),ha='left')
        ax.text(.97,-1.60,r'Yang–Mills term in $s_0 V^\ddagger$',c=A.blue,fontsize=10,va='center')
    for j,(p,e) in enumerate(zip(points,edges)):
        q=points[(j+1)%len(points)]
        if e=='V':A.wave(ax,p,q,waves=6)
        elif e=='L':A.majorana(ax,p,q)
        else:ax.plot(*zip(p,q),ls='--',lw=1.22,c=A.dark)
    for j,p in enumerate(points):A.dot(ax,p,j==0)
    A.dot(ax,branch,True)
    for x,y,s in verts:ax.text(x,y,s,color=A.blue if s=='insertion' else A.gray,fontsize=10,va='center',
                                ha='right' if s=='insertion' else 'left')

def main():
    p=ArgumentParser()
    for k in ('summary','closure','dest'):p.add_argument(k,type=Path)
    a=p.parse_args()
    summary,closure=[json.loads(p.read_text()) for p in (a.summary,a.closure)]
    r={r['family']:r for r in summary['packets']}
    assert len(r)==2 and all(x['pair']=='24' for x in r.values())
    w=closure['24']['master_rows']['box_2_6_20_10_30_10']
    assert w['complete'] and not S.expand(sum(map(S.sympify,[w['prior_literal'],*w['individual_literal'].values()])))
    assert all(x['literal_pole']==x['literal_explicit_hat_finite']=='0' for x in r.values())
    plt.rcParams.update({'font.family':'DejaVu Serif','mathtext.fontset':'stix'})
    f=plt.figure(figsize=(12.4,7.7),facecolor='white')
    f.text(.055,.936,r'Last full-transfer cancellations at order $g^5$',fontsize=24,c=A.dark)
    f.text(.055,.890,r'Majorana BMHV  ·  fixed open-color projection in $\mathcal{N}=1$ SU(2) SYM',fontsize=13,c=A.gray)
    f.text(.055,.825,r'Insertion: $(\nabla_{+\dot 1}b)_1b_2-b_1(\nabla_{+\dot 1}b)_2$, with $b_A=-\frac{1}{4}(\bar f_{++,A}+2i\lambda_A^{\ddagger-})$',
           fontsize=17,c=A.blue)
    for port,k,title,rect in [(.055,'gluino-pair','Gluino pair', [.049,.350,.448,.405]),
                             (.545,'vector-antifield','Vector antifield',[.537,.350,.43,.405])]:
        f.text(port,.764,title,fontsize=16,c=A.dark)
        diagram(f,rect,'gluino' if k=='gluino-pair' else 'vector')
        zz=complex(r[k]['literal_finite_at_mu2_1'][-1][1])
        f.text(port,.329,A.expr(zz),fontsize=19,c=A.blue)
        f.text(port,.281,rf'{r[k]["routed_checks"]} routes  ·  $1/\epsilon$ pole: $0$  ·  Explicit evanescent finite part: $0$',fontsize=10.7,c=A.gray)
    f.add_artist(plt.Line2D([.055,.945],[.256,.256],transform=f.transFigure,color=A.line,lw=.7))
    f.text(.055,.210,'Exact full-transfer box coefficient (one example)',fontsize=14,c=A.dark)
    f.text(.055,.144,r'$\left(-\frac{47449}{400}+\frac{14569i}{400}\right)_{\mathrm{prior}}'
           r'+\left(-\frac{2361}{50}+\frac{4367i}{50}\right)_{\mathrm{gluino\ pair}}'
           r'+\left(\frac{66337}{400}-\frac{9901i}{80}\right)_{\mathrm{vector\ antifield}}=0$',
           fontsize=20,c=A.blue)
    f.text(.055,.077,r'One example per family. Dotted connectors denote exterior substitutions, not propagators.  $\mu^2=1$.',fontsize=10,c=A.gray)
    f.text(.055,.045,r'Full family amplitudes in units of $g^5/(4\pi)^2$. The last 12 boxes and 7 triangles with genuine full transfer cancel exactly.',fontsize=10,c=A.gray)
    f.savefig(a.dest,dpi=200,facecolor='white')
if __name__=='__main__':main()
