"""Standalone test build of the fragment with the author's live preamble; cross-references resolve through the live
main.aux (copied, never modified). Output in ./build/."""
import pathlib, re, shutil, subprocess
here = pathlib.Path(__file__).resolve().parent
live = pathlib.Path.home() / ".gemini/antigravity/scratch/holomorphic-twist-article"
b = here / "build"; b.mkdir(exist_ok=True)
txt = (live / "main.tex").read_text()
pre = txt[: txt.index(r"\begin{document}")].replace(r"\usepackage[colorlinks=true,", "\\usepackage{xr-hyper}\n\\usepackage[colorlinks=true,", 1)
bib = re.search(r"\\begin\{thebibliography\}.*?\\end\{thebibliography\}", txt, re.S).group(0)
aux = [l for l in (live / "main.aux").read_text(errors="replace").splitlines() if l.startswith("\\newlabel")]
(b / "author_ext.aux").write_text("\\relax\n" + "\n".join(aux) + "\n")
frag = (here / "deformations_for_author.tex").read_text()
i = frag.index("% ------------------------------------------------ PART B")
partA, partB = frag[:i], frag[i:]
doc = (pre + "\\externaldocument{author_ext}\n\\begin{document}\n\\setcounter{section}{7}\n\\section{Part A host}\n\\setcounter{subsection}{1}\n\\subsection{Part A host}\n"
       + partA + "\n\\appendix\n\\setcounter{section}{3}\n" + partB + "\n" + bib + "\n\\end{document}\n")
(b / "fragment_test.tex").write_text(doc)
subprocess.run(["/Library/TeX/texbin/latexmk", "-pdf", "-interaction=nonstopmode", "fragment_test.tex"], cwd=b,
               stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
log = (b / "fragment_test.log").read_text(errors="replace")
print("errors", len(re.findall(r"^! ", log, re.M)), "overfull", len(re.findall(r"Overfull \\[hv]box", log)),
      "undefined", len(re.findall(r"LaTeX Warning: (?:Reference|Citation) .* undefined", log)),
      "multiply", len(re.findall(r"multiply defined", log)))
for m in re.finditer(r"(?:^! .*|Overfull \\[hv]box[^\n]*|LaTeX Warning: (?:Reference|Citation)[^\n]*)", log, re.M):
    print("  ", m.group(0))
m = re.search(r"Output written on [^\n]*", log); print(m.group(0) if m else "no output")
