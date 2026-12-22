from pathlib import Path
import tempfile,os,subprocess as sp,shutil
out=Path('figures').resolve()
def run(cmd):
 p=sp.run(cmd.split(),stdout=sp.PIPE,stderr=sp.STDOUT)
 if p.returncode:raise RuntimeError(p.stdout.decode(errors='replace')[0:450])
def line(a,b,curve=0,kind='Straight',color='0.08 0.23 0.34'):
 return rf'\special{{ps::{color} setrgbcolor}}\FAProp{a}{b}({curve},){{{kind}}}{{0}}'
def vert(a,c=0):
 return rf'\special{{ps::0.05 0.16 0.24 setrgbcolor}}\FAVert{a}{{{c}}}'
def graph(name,body):
 Path('g.tex').write_text(r'''\documentclass{article}
\usepackage{feynarts}
\pagestyle{empty}
\begin{document}
\setlength{\unitlength}{1pt}
\begin{feynartspicture}(120,120)(1,1)
\FADiagram{}
'''+body+r'''\end{feynartspicture}
\end{document}''')
 run('latex -halt-on-error g.tex');run('dvips -q -o g.ps g.dvi');run('ps2pdf g.ps g.pdf');run('pdfcrop --margins 3 g.pdf '+str(out/(name+'.pdf')))
with tempfile.TemporaryDirectory() as tmp:
 shutil.copy(Path.home()/'Library/Mathematica/Applications/FeynArts-3.12/feynarts.sty',tmp)
 os.chdir(tmp)
 navy='0.08 0.23 0.34'; red='0.83 0.24 0.12'; green='0.01 0.49 0.44'
 for j in range(4):
  points=[(10,2),(3,14),(17,14)]
  graph('triangle'+str(j),''.join(line(a,b,0,'Straight',red if i==j else navy) for i,(a,b) in enumerate(zip(points,points[1:]+points[:1])))+line((3,14),(0,19),0,'Straight',green)+line((17,14),(20,19),0,'Straight',green)+''.join(vert(a) for a in points))
 for name,kind,kind2,c,d in [('bubble','ScalarDash','ScalarDash',navy,navy),('short','Straight','Straight',red,navy),('double','Straight','Straight',red,green),('aa','Sine','Sine',navy,navy),('mixed','Straight','ScalarDash',green,navy)]:
  graph(name,line((1,10),(14,10),.62,kind,c)+line((1,10),(14,10),-.62,kind2,d)+line((14,10),(20,10),0,'Straight',green)+vert((1,10))+vert((14,10)))
 graph('ct',line((2,10),(18,10),0,'Straight',green)+vert((2,10),1))
