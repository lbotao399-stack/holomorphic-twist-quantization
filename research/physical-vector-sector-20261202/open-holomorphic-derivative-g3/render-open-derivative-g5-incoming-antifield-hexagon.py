#!/usr/bin/env python3
"""Render the full ordinary incoming linear rigid-plus hexagon subtotal."""
from argparse import ArgumentParser
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
H=Path(__file__).resolve().parent
A=SourceFileLoader('panel',str(H/'render-open-derivative-g5-incoming-pentagon-triangle.py')).load_module()

def main():
    p=ArgumentParser()
    for k in ('numeric','audit','dest'):p.add_argument(k,type=Path)
    p.add_argument('--witness',type=Path)
    a=p.parse_args()
    d=json.loads(a.numeric.read_text())
    audit=json.loads(a.audit.read_text())
    assert audit['finished'] and audit['checked_geometries']==84
    z=complex(d['results']['rigid-plus'][-1]['literal_finite'])
    plt.rcParams.update({'font.family':'DejaVu Serif','mathtext.fontset':'stix'})
    F=plt.figure(figsize=(11.9,6.55),facecolor='white')
    F.text(.057,.935,r'Incoming gaugino-antifield hexagons at order $g^5$',color=A.dark,fontsize=23)
    F.text(.057,.882,r'One-loop Majorana BMHV in $\mathcal{N}=1$ SU(2) SYM  ·  fixed open-color projection',color=A.gray,fontsize=13)
    F.text(.057,.804,r'Insertion: $(\nabla_{+\dot 1}b)_1b_2-b_1(\nabla_{+\dot 1}b)_2$, with $b_A=-\frac{1}{4}(\bar f_{++,A}+2i\lambda_A^{\ddagger-})$',
           color=A.blue,fontsize=17)
    ax=F.add_axes([.056,.19,.47,.56])
    ax.set_xlim(-2.7,2.7); ax.set_ylim(-2.15,2.18); ax.set_aspect('equal'); ax.axis('off')
    src=(-1.46,0)
    ring=[src,(-.75,1.05),(.62,1.05),(1.34,0),(.62,-1.05),(-.75,-1.05)]
    for i,u in enumerate(ring):A.wave(ax,u,ring[(i+1)%6],waves=7)
    for i,u in enumerate(ring):A.dot(ax,u,i==0)
    ax.text(-1.77,.28,'two-leg\\ninsertion'.replace('\\n','\n'),ha='right',va='center',fontsize=10.5,color=A.blue)
    outward=[(-1.16,1.70),(1.05,1.74),(2.01,0),(1.05,-1.73),(-1.2,-1.73)]
    for i,(u,v) in enumerate(zip(ring[1:],outward),1):
        if i==2:
            A.leg(ax,u,v,r'$\lambda^{\ddagger+}$',kind='antifield',offset=(.19,.11),ha='left')
        else:
            A.leg(ax,u,v,rf'$V_{{\mu_{i if i<2 else i-1}}}$',offset=(.12 if v[0]>0 else -.12,.1 if v[1]>0 else -.07),
                  ha='left' if v[0]>0 else 'right')
    labels=[(-.64,1.27),(1.02,.94),(-.15,-.18),(.76,-.92),(-.54,-1.31)]
    for i,(x,y) in enumerate(labels,1):
        ax.text(x,y,r'rigid $\lambda^{\ddagger+}VV$' if i==2 else r'Yang–Mills $VVV$',
                color=A.gray,fontsize=9.5,ha='left',va='center')
    F.text(.552,.660,'Full rigid-plus incoming subtotal',color=A.dark,fontsize=16)
    F.text(.552,.583,A.expr(z),color=A.blue,fontsize=20)
    F.text(.552,.497,r'$1/\epsilon$ pole: $0$    ·    Explicit evanescent finite part: $0$',color=A.gray,fontsize=12)
    F.text(.552,.409,'Five placements of the rigid-action vertex.',color=A.gray,fontsize=11.8)
    F.text(.552,.368,'The diagram shows one representative placement.',color=A.gray,fontsize=11.8)
    F.text(.552,.286,'Five selected box coefficients agree exactly',color=A.gray,fontsize=11.8)
    F.text(.552,.246,'between barred cuts and Laurent reduction.',color=A.gray,fontsize=11.8)
    if a.witness:
        witness=json.loads(a.witness.read_text())
        if 'masters' in witness:
            assert len(witness['masters'])==5 and all(x['signed_residual']=='0' for x in witness['masters'].values())
            statement='All five targeted full-transfer boxes cancel in the included sum.'
        elif 'residual_signed_curvature_coefficients' in witness:
            assert list(witness['residual_signed_curvature_coefficients'].values()).count('0')==4
            statement='Four targeted full-transfer boxes cancel in the included sum.'
        else:
            assert witness['signed_remaining_with_this_channel']=='0'
            statement='One full-transfer box cancels after both rigid-minus end placements.'
        F.text(.552,.184,statement,color=A.blue,fontsize=10.4)
    F.add_artist(plt.Line2D([.057,.944],[.146,.146],transform=F.transFigure,color=A.line,lw=.7))
    F.text(.057,.101,r'Literal insertion normalization, $\mu^2=1$. Shown before the full Ward sum; this amplitude is not $s_1$.',color=A.gray,fontsize=10.7)
    F.savefig(a.dest,dpi=200,facecolor='white')
if __name__=='__main__':main()
