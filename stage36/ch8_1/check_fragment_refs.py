"""Check that every \\ref/\\eqref/\\cite of the author-facing fragment resolves in the author's live article
(its main.aux and bibliography) or inside the fragment itself."""
import pathlib, re, sys
here = pathlib.Path(__file__).resolve().parent
live = pathlib.Path.home() / ".gemini/antigravity/scratch/holomorphic-twist-article"
frag = re.sub(r"(?<!\\)%.*", "", (here / "deformations_for_author.tex").read_text())
aux = (live / "main.aux").read_text(errors="replace")
known = set(re.findall(r"\\newlabel\{([^}]+)\}", aux)) | set(re.findall(r"\\label\{([^}]+)\}", frag))
bib = set(re.findall(r"\\bibitem\{([^}]+)\}", (live / "main.tex").read_text()))
refs = set(re.findall(r"\\(?:eq)?ref\{([^}]+)\}", frag))
cites = {k.strip() for m in re.findall(r"\\cite(?:\[[^\]]*\])?\{([^}]+)\}", frag) for k in m.split(",")}
own = set(re.findall(r"\\label\{([^}]+)\}", frag))
clash = own & set(re.findall(r"\\newlabel\{([^}]+)\}", aux))
bad = sorted(refs - known); badc = sorted(cites - bib)
print("refs", len(refs), "unresolved", bad)
print("cites", len(cites), "missing", badc)
print("labels", len(own), "clashing with live labels", sorted(clash))
sys.exit(1 if bad or badc or clash else 0)
