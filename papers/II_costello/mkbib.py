import re,glob,os
src=open('../../article_rewrite/main.tex').read()
items=re.findall(r'(\\bibitem\{([^}]+)\}.*?)(?=\\bibitem\{|\\end\{thebibliography\})',src,re.S)
bib={k:t.strip() for t,k in items}
# entries not in article_rewrite (same text as Paper I's bibliography)
bib.setdefault('DuganGrinstein', r'\bibitem{DuganGrinstein} M.~J.~Dugan and B.~Grinstein, \emph{On the vanishing of evanescent operators}, Phys.\ Lett.\ B \textbf{256} (1991), 239--244.')
cited=set()
for f in glob.glob('*.tex'):
    if f in ('bibliography.tex',): continue
    for m in re.finditer(r'\\cite(?:\[[^\]]*\])?\{([^}]*)\}',open(f).read()):
        for k in m.group(1).split(','): cited.add(k.strip())
out=['\\begin{thebibliography}{99}\\footnotesize\\setlength{\\itemsep}{0.2pt}\\setlength{\\parskip}{0pt}']
comp={'PaperI','PaperII','PaperIII'}
missing=[]
for k in sorted(cited-comp, key=lambda k: list(bib).index(k) if k in bib else 999):
    if k in bib: out.append(bib[k])
    else: missing.append(k)
compsrc=open('../companions.bib.tex').read()
citm=re.findall(r'(\\bibitem\{([^}]+)\}.*?)(?=\\bibitem\{|$)',compsrc,re.S)
for t,k in citm:
    if k in cited: out.append(t.strip())
out.append('\\end{thebibliography}')
open('bibliography.tex','w').write('\n'.join(out)+'\n')
print('missing',missing,'n',len(out)-2)
