#!/usr/bin/env python3
"""Draw the corrected gauge-insertion triangle and fixed finite Ward result."""
from importlib.machinery import SourceFileLoader
from pathlib import Path
import json
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import sympy as S
H=Path(__file__).resolve().parent
A=SourceFileLoader("ink",str(H/"render-open-derivative-g5-incoming-pentagon-triangle.py")).load_module()
out=Path(sys.argv[1]); d=out.parent
data=json.loads((d/"g5-color-fixed-gauge.json").read_text())
r,=[r for r in data['rows'] if r[:3]==[['gg','mix'],4,6]]
assert len(r[6])==1
p,h=[-S.sympify(r[6][0][i])/4 for i in (2,3)]
assert (p,h)==(-S.Rational(1,4)-S.I/4,S.Rational(1,8)+S.I/8)
cl=json.loads((d/"g5-color-fixed-ordinary-complete-local-matching.json").read_text())
assert cl["unit_scale_literal_ordinary_minus_primitive"]=="0"
assert not any(cl["residual_master_counts"].values())
val=S.sympify(cl["literal_ordinary_exact_rational_piece_including_hat"])
plt.rcParams.update({"font.family":"DejaVu Serif","mathtext.fontset":"stix"})
f=plt.figure(figsize=(11.7,7.0),facecolor="white")
f.text(.055,.936,r"Finite Ward match at order $g^5$",fontsize=25,c=A.dark)
f.text(.055,.887,r"Majorana BMHV  ·  fixed open colors in $\mathcal{N}=1$ SU(2) SYM",fontsize=13,c=A.gray)
f.text(.055,.823,r"Gauge variation of $(\nabla_{+\dot1}b)_1b_2-b_1(\nabla_{+\dot1}b)_2$,"
       r" with $b_A=-\frac{1}{4}(\bar f_{++,A}+2i\lambda_A^{\ddagger-})$",fontsize=16,c=A.blue)
ax=f.add_axes([.06,.29,.53,.445])
ax.set(xlim=(-3.2,2.9),ylim=(-1.7,1.7));ax.axis("off");ax.set_aspect("equal")
x,y,z=(-.95,0),(.82,.87),(.82,-.87)
A.wave(ax,x,y,waves=7);A.majorana(ax,y,z);ax.plot(*zip(z,x),ls="--",lw=1.15,c=A.dark)
for pt,mark in [(x,True),(y,False),(z,False)]:A.dot(ax,pt,mark)
ends=[(-2.20,1.10),(-2.47,.42),(-2.47,-.42),(-2.20,-1.10)]
for j,(pt,col) in enumerate(zip(ends,(2,3,1,2)),1):
    A.leg(ax,x,pt,rf"$V_{{\mu_{j}}}^{{{col}}}$",offset=(-.12,.04),ha="right")
A.leg(ax,y,(1.70,1.43),r"$\bar\lambda^1$",kind="fermion",offset=(.12,.05),ha="left")
ax.text(-.98,-.30,"gauge insertion",color=A.blue,fontsize=11,ha="center")
ax.text(1.08,.49,r"$\bar\lambda V\lambda$",c=A.gray,fontsize=12)
ax.text(1.05,-.91,r"$\bar c\,\partial_\mu(s_0V_\mu)_{\rm rigid}$",c=A.gray,fontsize=12)
f.text(.63,.707,"Shown: outgoing gauge triangle",c=A.dark,fontsize=16)
f.text(.63,.619,r"$1/\epsilon$ coefficient: $" + S.latex(p) + "$",fontsize=18,c=A.blue)
f.text(.63,.536,r"Explicit hat finite: $" + S.latex(h) + "$",fontsize=17,c=A.blue)
f.text(.63,.461,r"Units: $g^5/(4\pi)^2$",c=A.gray,fontsize=12)
f.add_artist(plt.Line2D([.055,.945],[.266,.266],transform=f.transFigure,color=A.line,lw=.7))
f.text(.055,.205,"Full ordinary Ward sum in this projection",c=A.dark,fontsize=15)
f.text(.055,.121,r"All scalar masters cancel; finite term: $" + S.latex(val) + "$",fontsize=21,c=A.blue)
f.text(.055,.061,"This agrees exactly with the separate primitive marked calculation.",fontsize=11,c=A.gray)
f.savefig(out,dpi=165,facecolor="white")
