#!/usr/bin/env python3
"""Write bibliography.tex with exactly the entries cited in Paper I (taken verbatim from
article_rewrite/main.tex and, for the companions, from papers/companions.bib.tex)."""
import pathlib, re
PAPER = pathlib.Path(__file__).resolve().parent.parent
art = (PAPER.parent.parent / "article_rewrite" / "main.tex").read_text(encoding="utf-8")
comp = (PAPER.parent / "companions.bib.tex").read_text(encoding="utf-8")
def items(txt):
    d = {}
    for m in re.finditer(r"\\bibitem\{([^}]+)\}(.*?)(?=\n\\bibitem|\n\\end\{thebibliography\}|\Z)", txt, re.S):
        d[m.group(1)] = m.group(0).strip()
    return d
pool = items(art)
EXTRA = r"""\bibitem{Siegel1979} W.~Siegel, \emph{Supersymmetric dimensional regularization via dimensional reduction}, Phys.\ Lett.\ B \textbf{84} (1979), 193--196.
\bibitem{DuganGrinstein} M.~J.~Dugan and B.~Grinstein, \emph{On the vanishing of evanescent operators}, Phys.\ Lett.\ B \textbf{256} (1991), 239--244.
\bibitem{Zimmermann1973} W.~Zimmermann, \emph{Normal products and the short distance expansion in the perturbation theory of renormalizable interactions}, Annals Phys.\ \textbf{77} (1973), 570--601.
\bibitem{Bonneau1980a} G.~Bonneau, \emph{Zimmermann identities and renormalization group equation in dimensional renormalization}, Nucl.\ Phys.\ B \textbf{167} (1980), 261--284.
\bibitem{Bonneau1980b} G.~Bonneau, \emph{Trace and axial anomalies in dimensional renormalization through Zimmermann like identities}, Nucl.\ Phys.\ B \textbf{171} (1980), 477--508.
"""
pool.update(items(EXTRA))
pool.update({k: v.replace("in preparation.", "in preparation (2026).") for k, v in items(comp).items()})
order = list(items(art).keys())
cited = set()
for f in PAPER.glob("*.tex"):
    if f.name in ("bibliography.tex",):
        continue
    t = re.sub(r"(?<!\\)%.*", "", f.read_text(encoding="utf-8"))
    for m in re.finditer(r"\\cite(?:\[[^\]]*\])?\{([^}]*)\}", t):
        cited.update(k.strip() for k in m.group(1).split(",") if k.strip())
missing = sorted(cited - set(pool))
LATE = ("Zimmermann1973", "Bonneau1980a", "Bonneau1980b")  # added after the split: kept last so earlier numbers stay
keys = ([k for k in order if k in cited] + [k for k in items(EXTRA) if k in cited and k not in LATE]
        + [k for k in ("PaperII", "PaperIII") if k in cited] + [k for k in LATE if k in cited])
body = "\n".join(pool[k] for k in keys)
out = ("\\begin{thebibliography}{99}\\footnotesize\\setlength{\\itemsep}{0.2pt}\\setlength{\\parskip}{0pt}\n"
       + body + "\n\\end{thebibliography}\n")
(PAPER / "bibliography.tex").write_text(out, encoding="utf-8")
print(f"{len(keys)} entries; missing: {missing}")
