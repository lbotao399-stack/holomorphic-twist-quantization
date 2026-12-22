from pathlib import Path
from subprocess import run
import fitz
f=Path('figures')
head=r'''\documentclass[tikz,border=1pt]{standalone}
\usepackage{amsmath,amssymb,newpxtext,newpxmath}
\usetikzlibrary{arrows.meta,calc}
\definecolor{ink}{HTML}{123C56}\definecolor{sea}{HTML}{00776D}\definecolor{rust}{HTML}{C14222}
\begin{document}
\begin{tikzpicture}[font=\small,text=ink,line width=.9pt,>=Stealth]
\fill[ink!3] (0,0) rectangle (16,3.3);
'''
def plate(n,body):
 t=head+body+r'\end{tikzpicture}\end{document}'
 (f/'plate.tex').write_text(t)
 run('pdflatex -interaction=batchmode -halt-on-error plate.tex'.split(),cwd=f,check=True,stdout=-1)
 (f/'plate.pdf').replace(f/(n+'.pdf'))
 with fitz.open(f/(n+'.pdf')) as d:d[0].get_pixmap(matrix=fitz.Matrix(3,3)).save(f/(n+'.png'))
def row(n,cols):
 s=''
 for j,(name,title,eq) in enumerate(cols):
  x=16*(j+.5)/len(cols)
  if j:s+=rf'\draw[ink!18] ({16*j/len(cols)},.23)--++(0,2.84);'
  s+=rf'\node[font=\sffamily\bfseries\footnotesize,text=sea] at ({x},2.92) {{{title}}};'
  if name:s+=rf'\node at ({x},1.71) {{\includegraphics[width=3.25cm,height=1.56cm,keepaspectratio]{{{name}.pdf}}}};'
  s+=rf'\node at ({x},.435) {{${eq}$}};'
 plate(n,s)
row('opening',[('bubble','Physical insertion',r'\bar\phi_i\bar\phi_j'),('ct','Local subtraction',r'\mathcal F^k W_{ijk}(0)'),('triangle1','Ward boundary',r'Q_1')])
row('subtract',[('bubble','Two scalar lines',r'(t+s)^{-2}'),('ct','Operator counterterm',r'-\log(1/(\varepsilon\mu^2))'),('short','Transport',r'\varepsilon\,d t/(t+\varepsilon)^2')])
row('marks',[('short','Short boundary',r'\varepsilon e^{-\varepsilon q^2}'),('double','Two different marks',r'(e^{-\varepsilon q^2}-1)\,t e^{-t k^2}'),('triangle0','Ordinary variation',r'(e^{-\varepsilon q^2}-1)')])
row('contact',[('mixed','One complementary line',r'\mathcal F\ \longleftrightarrow\ \bar{\mathcal F}'),('double','Complementary bubble',r'0'),('triangle3','Retained cycle',r'b\leftrightarrow c,\quad\beta\leftrightarrow\gamma')])
row('cuts',[(f'triangle{j}',f'Cut {j}',rf'\alpha_{j}\det(p,k)') for j in range(3)])
row('pairs',[('bubble','Scalar and scalar',r'1/6'),('triangle3','Spinor and scalar',r'(1/2+\log(3/2))/3'),('aa','Two connections',r'\int_0^1 4(1-t)\,dt=2')])
row('ward',[('triangle0','Physical contact',r'-\tfrac13\log(3/2)'),('bubble','Vary before transport',r'1/6'),('triangle3','Vary after transport',r'(1/2+\log(3/2))/3')])
plate('simplex',r'''
\coordinate (X) at (1,.42);\coordinate (Y) at (6,.42);\coordinate (Z) at (3.5,2.89);\coordinate (M) at (3.5,1.243);
\foreach \a/\b/\c in {X/Y/rust,Y/Z/sea,Z/X/ink}{\fill[\c!18] (\a)--(\b)--(M)--cycle;\draw[\c] (\a)--(\b);}
\foreach \a in {X,Y,Z}{\draw[ink!60] (\a)--(M);\fill[ink] (\a) circle(1.5pt);}
\node[left] at (X) {$0$};\node[right] at (Y) {$p$};\node[right] at (Z) {$p+k$};
\node at (2.64,1.5) {$1$};\node at (4.36,1.5) {$0$};\node at (3.5,.79) {$2$};
\draw[->,sea] (6.8,1.57)--(8.1,1.57);
\node at (11.83,2.47) {$\alpha_j\leq\alpha_l,\alpha_m$};
\node at (11.83,1.58) {$\displaystyle\frac{d\alpha_1\,d\alpha_2}{\alpha_j}\ \alpha_j\det(p,k)$};
\node at (11.83,.62) {$\displaystyle\int_{\Delta_j}d\alpha_1\,d\alpha_2=\frac16$};''')
plate('shift',r'''
\foreach \x/\l in {1.5/i,8.2/j}{\fill[ink] (\x,2.4) circle(2.3pt) node[above] {$z_\l$};\draw[ink!35,dashed] (\x,2.32)--(\x,.6);}
\draw[sea,->] (8.2,2.3)--(5.7,1.05);\draw[rust,->] (1.5,2.3)--(5.5,1.05);
\fill[sea] (5.6,.97) circle(2pt) node[below] {$u z_j+(1-u)z_i$};
\draw[->] (10,.6)--(15,.6) node[right] {$u$};\draw[->] (10,.6)--(10,2.94);
\draw[sea] (10,.6)--(12.3,1.61);\draw[sea,dotted] (12.3,1.61)--(12.3,2.62);\draw[sea] (12.3,2.62)--(14.6,2.62);
\draw[rust,dashed] (12.3,1.61)--(14.6,2.62);\node at (12.3,.3) {$1/2$};\node at (14.6,.3) {$1$};
\node[sea] at (13.5,2.96) {$\gamma$};\node[rust] at (14,1.46) {$b,\beta,w$};''')
plate('sites',r'''
\foreach \x/\l in {0/0,5.33/1,10.66/2}{
\begin{scope}[shift={(\x,0)}]
\foreach \j in {1,...,5}{\fill[ink!40] (\j*.72+.53,.91) circle(2.6pt);}
\ifnum\l=0\draw[sea] (2.69,.91)..controls (1,2.9) and (4.38,2.9)..(2.69,.91);\node at (2.69,.37) {one slot};\fi
\ifnum\l=1\draw[sea] (1.97,.91) ..controls (1.97,2.91) and (3.41,2.91)..(3.41,.91);\node at (2.69,.37) {two slots};\fi
\ifnum\l=2\draw[rust] (1.25,.91)..controls (1.25,3.04) and (2.69,3.04)..(2.69,.91)..controls (2.69,3.04) and (4.13,3.04)..(4.13,.91);\node at (2.69,.37) {at least two loops};\fi
\end{scope}}''')
plate('collapse',r'''
\foreach \x/\l/\c in {2.4/{q^2\int_\varepsilon^L e^{-tq^2}\,dt}/ink,8/{e^{-\varepsilon q^2}}/rust,13.6/{e^{-Lq^2}}/sea}{
\draw[\c,very thick] (\x-1.42,1.82)--(\x+1.42,1.82);
\foreach \d in {-1,1}{\fill[ink] (\x+1.42*\d,1.82) circle(2.6pt);\draw[ink] (\x+2*\d,2.42)--(\x+1.42*\d,1.82)--(\x+2*\d,1.22);}
\node at (\x,.51) {$\l$};}
\node at (5.2,1.82) {$=$};\node at (10.8,1.82) {$-$};\node[above,rust] at (8,2.26) {short};\node[above,sea] at (13.6,2.26) {long};''')
plate('route',r'''
\foreach \x/\y/\t in {3/1.65/{Physical gauge classes},8/2.71/{Physical BV jets},13/1.65/{Holomorphic jets},8/.52/{Split heat gauge}}{
\node[fill=white,draw=ink!25,inner sep=5pt,font=\sffamily\small] at (\x,\y) {\t};}
\draw[sea,->] (4.3,2.08)--(6.35,2.64) node[midway,above] {$J_{\rm phys}$};
\draw[ink,->] (6.5,2.35)--(4.98,1.86);
\draw[rust,->] (8.02,2.31)--(8.02,.93) node[midway,right] {transport};
\draw[sea,->] (9.6,.58)--(11.5,1.22) node[midway,below] {project};
\draw[ink,->] (11.34,1.48)--(9.31,.89);
\node[font=\footnotesize] at (3,.58) {$Q^{\rm phys}$};
\node[font=\footnotesize] at (13,2.66) {$Q^{\rm hol}$};''')
plate('degree',r'''
\foreach \x/\t/\l/\c in {2.65/{Two contacts}/{1\/\varepsilon^2}/rust,8/{One Taylor pair}/{p^2\/\varepsilon}/ink,13.35/{Two Taylor pairs}/{(p^2)^2}/sea}{
\node[font=\sffamily\small,text=\c] at (\x,2.85) {\t};
\draw[->,ink!45] (\x-1.7,.87)--(\x+1.76,.87);
\draw[->,ink!45] (\x-1.7,.87)--(\x-1.7,2.52);}
\draw[rust] plot[domain=.1:3,samples=35] ({1+\x},{.98+.27/(\x+.36)^2});
\draw[ink] plot[domain=.1:3,samples=35] ({6.35+\x},{.98+.61/(\x+.36)});
\draw[sea] (11.76,1.63)--(14.87,1.63);
\node at (2.65,.41) {$1/(36\varepsilon^2)$};
\node at (8,.41) {$-p^2/(72\varepsilon)$};
\node at (13.35,.41) {$(p^2)^2/288$};''')
row('current',[('triangle0','Current insertion',r'\pi D_1^{(1)}\iota'),('ct','Projection correction',r'-\pi D_0^{(1)}hD_1^{(0)}\iota'),('ct','Source correction',r'-\pi D_1^{(0)}hD_0^{(1)}\iota')])
row('variations',[('ct','Action vertex',r'(S^{\mathrm{CT}}_1,\mathcal O)'),('short','Vary the source',r's_0(\mathcal O^{\mathrm{CT}}_1)'),('ct','Subtract the variation',r'-(s_0\mathcal O)^{\mathrm{CT}}_1')])
