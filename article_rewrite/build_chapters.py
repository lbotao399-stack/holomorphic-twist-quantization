#!/usr/bin/env python3
"""Build standalone per-chapter PDFs (chapters/*.pdf) from main.tex + main.aux.

Preserves identical section, theorem, equation, figure, table, and citation numbers
from main.pdf, resolves all cross-chapter references via xr-hyper without duplicate
labels, verifies zero LaTeX errors / undefined refs / Overfull boxes, and cleans
intermediate build artifacts inside chapters/.
"""
from __future__ import annotations

import pathlib
import re
import subprocess
import sys

CHAPTERS: list[tuple[str, str, bool, int]] = [
    ("ch01_intro", "ch01_intro", False, 0),
    ("ch02_symmetry", "ch02_symmetry", False, 1),
    ("ch03_dr", "ch03_dr", False, 2),
    ("ch04_costello", "ch04_costello", False, 3),
    ("ch05_twist_map", "ch05_twist_map", False, 4),
    ("ch06_one_loop", "ch06_one_loop", False, 5),
    ("ch07_all_loop", "ch07_all_loop", False, 6),
    ("ch08_deformations", "ch07c_deformations", False, 7),
    ("ch09_workflow", "ch07a_workflow", False, 8),
    ("ch10_two_loop", "ch07b_two_loop", False, 9),
    ("ch11_foundations", "ch08_foundations", False, 10),
    ("ch12_brackets", "ch08a_brackets", False, 11),
    ("ch13_ring", "ch08b_ring", False, 12),
    ("ch14_n4", "ch09_n4", False, 13),
    ("ch15_conclusion", "ch10_conclusion", False, 14),
    ("appA_conventions", "appendix_a_conventions", True, 0),
    ("appB_two_loop", "appendix_b_two_loop", True, 1),
    ("appC_enumeration", "appendix_c_enumeration", True, 2),
    ("appD_graphs", "appendix_d_graphs", True, 3),
]


def parse_main(main_tex: pathlib.Path) -> tuple[str, str, dict[str, str]]:
    txt = main_tex.read_text(encoding="utf-8")
    doc_idx = txt.index(r"\begin{document}")
    preamble = txt[:doc_idx]
    # Inject xr-hyper right before hyperref and set graphicspath to parent dir
    preamble = preamble.replace(
        r"\usepackage[colorlinks=true,",
        "\\usepackage{xr-hyper}\n\\usepackage[colorlinks=true,",
    )
    preamble += "\n\\graphicspath{{../}}\n\\makeatletter\\def\\input@path{{../}}\\makeatother\n"

    # Extract maketitle + abstract block for ch01_intro
    front_body = "\\maketitle\\vspace{-1.6em}\n\\input{../ch00_abstract}"

    # Extract bibliography entries
    bib_m = re.search(r"\\begin\{thebibliography\}\{99\}[^\n]*\n(.*?)\\end\{thebibliography\}", txt, re.S)
    bib_map: dict[str, str] = {}
    if bib_m:
        raw_bib = bib_m.group(1)
        parts = re.split(r"(?=\\bibitem\{)", raw_bib)
        for p in parts:
            m = re.match(r"\\bibitem\{([^}]+)\}\s*(.*)", p.strip(), re.S)
            if m:
                bib_map[m.group(1)] = m.group(2).strip()
    return preamble, front_body, bib_map


def parse_aux(main_aux: pathlib.Path) -> tuple[list[tuple[str, str]], dict[str, str]]:
    newlabels: list[tuple[str, str]] = []
    bibcites: dict[str, str] = {}
    for line in main_aux.read_text(encoding="utf-8", errors="replace").splitlines():
        m = re.match(r"\\newlabel\{([^}]+)\}\{(.*)\}\s*$", line)
        if m:
            newlabels.append((m.group(1), line))
        bm = re.match(r"\\bibcite\{([^}]+)\}\{([^}]+)\}", line)
        if bm:
            bibcites[bm.group(1)] = bm.group(2)
    return newlabels, bibcites


def collect_labels_and_cites(sec_tex: pathlib.Path, extra_tex: str = "") -> tuple[set[str], list[str]]:
    txt = extra_tex + "\n" + sec_tex.read_text(encoding="utf-8")
    # follow \input{...} of sibling files so their labels count as local
    for inp in re.findall(r"\\input\{([^}]+)\}", txt):
        sib = sec_tex.parent / (inp if inp.endswith(".tex") else inp + ".tex")
        if sib.exists() and sib != sec_tex:
            txt += "\n" + sib.read_text(encoding="utf-8")
    txt_nocomment = re.sub(r"(?<!\\)%.*", "", txt)
    labels = set(re.findall(r"\\label\{([^}]+)\}", txt_nocomment))
    cites_seen: list[str] = []
    for m in re.finditer(r"\\cite(?:\[[^\]]*\])?\{([^}]+)\}", txt_nocomment):
        for k in m.group(1).split(","):
            ks = k.strip()
            if ks and ks not in cites_seen:
                cites_seen.append(ks)
    return labels, cites_seen


def main() -> int:
    root = pathlib.Path(__file__).resolve().parent
    main_tex = root / "main.tex"
    main_aux = root / "main.aux"
    if not main_aux.exists():
        print("ERROR: main.aux missing; compile main.tex first.", file=sys.stderr)
        return 1

    out_dir = root / "chapters"
    out_dir.mkdir(exist_ok=True)

    preamble, front_body, bib_map = parse_main(main_tex)
    all_newlabels, bibcites = parse_aux(main_aux)
    latexmk = "/Library/TeX/texbin/latexmk"

    failures = 0
    summary_rows: list[tuple[str, int, int, int, int]] = []

    for slug, src_stem, is_app, sec_counter in CHAPTERS:
        src_path = root / f"{src_stem}.tex"
        extra = front_body if slug == "ch01_intro" else ""
        local_labels, local_cites = collect_labels_and_cites(src_path, extra)

        # Write filtered external aux without local labels
        ext_aux = out_dir / f"{slug}_ext.aux"
        ext_lines = ["\\relax"]
        for lbl, raw_line in all_newlabels:
            if lbl not in local_labels and not lbl.startswith("tocindent"):
                ext_lines.append(raw_line)
        ext_aux.write_text("\n".join(ext_lines) + "\n", encoding="utf-8")

        # Sort cited keys in main.pdf numeric order
        ordered_cites = sorted(
            [k for k in local_cites if k in bib_map],
            key=lambda k: int(bibcites.get(k, "999")),
        )
        # Also include any secondary \cite inside those bib entries
        added = True
        while added:
            added = False
            for k in list(ordered_cites):
                for m in re.finditer(r"\\cite(?:\[[^\]]*\])?\{([^}]+)\}", bib_map[k]):
                    for subk in m.group(1).split(","):
                        sk = subk.strip()
                        if sk in bib_map and sk not in ordered_cites:
                            ordered_cites.append(sk)
                            added = True
            ordered_cites.sort(key=lambda k: int(bibcites.get(k, "999")))

        bib_tex = ""
        if ordered_cites:
            items = [
                f"\\bibitem[{bibcites.get(k, '?')}]{{{k}}} {bib_map[k]}"
                for k in ordered_cites
            ]
            bib_tex = (
                "\n\\begin{thebibliography}{99}\\footnotesize\\setlength{\\itemsep}{0.2pt}\\setlength{\\parskip}{0pt}\n"
                + "\n".join(items)
                + "\n\\end{thebibliography}\n"
            )

        if slug == "ch01_intro":
            header_body = front_body + "\n\\vspace{0.4em}\\noindent\\rule{\\textwidth}{0.45pt}\\medskip\n"
        else:
            kind_lbl = f"Appendix {chr(ord('A') + sec_counter)}" if is_app else f"Chapter {sec_counter + 1}"
            header_body = (
                "\\noindent{\\footnotesize\\color{black!65}\\textit{Perturbative Quantization, "
                "the Four-Dimensional Holomorphic Twist, and the Physical Supercharge}"
                "\\hfill \\textbf{" + kind_lbl + "}}\\par"
                "\\vspace{2pt}\\noindent\\rule{\\textwidth}{0.4pt}\\vspace{4pt}\n"
            )

        counter_setup = (
            f"\\appendix\n\\setcounter{{section}}{{{sec_counter}}}\n"
            if is_app
            else f"\\setcounter{{section}}{{{sec_counter}}}\n"
        )

        ch_tex = (
            preamble
            + f"\\externaldocument{{{slug}_ext}}[../article_rewrite.pdf]\n"
            + "\\begin{document}\n"
            + header_body
            + counter_setup
            + f"\\input{{../{src_stem}}}\n"
            + bib_tex
            + "\\end{document}\n"
        )
        tex_file = out_dir / f"{slug}.tex"
        tex_file.write_text(ch_tex, encoding="utf-8")

        cmd = [latexmk, "-pdf", "-interaction=nonstopmode", f"{slug}.tex"]
        proc = subprocess.run(
            cmd,
            cwd=out_dir,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            encoding="utf-8",
            errors="replace",
        )
        log_file = out_dir / f"{slug}.log"
        log_txt = log_file.read_text(encoding="utf-8", errors="replace") if log_file.exists() else ""

        n_err = len(re.findall(r"^! ", log_txt, re.M))
        n_undef = len(re.findall(r"LaTeX Warning: (?:Reference|Citation) .* undefined", log_txt))
        n_mult = len(re.findall(r"LaTeX Warning: Label .* multiply defined", log_txt))
        n_over = len(re.findall(r"Overfull \\[hv]box", log_txt))
        pm = re.search(r"Output written on [^\n]*?\((\d+) pages?", log_txt)
        pages = int(pm.group(1)) if pm else 0

        summary_rows.append((slug, pages, n_err, n_undef + n_mult, n_over))
        if proc.returncode != 0 or n_err or n_undef or n_mult or n_over:
            failures += 1
            print(f"[FAIL] {slug}: rc={proc.returncode}, pages={pages}, err={n_err}, undef/mult={n_undef+n_mult}, overfull={n_over}")
            for m in re.finditer(r"(?:^! .*|LaTeX Warning: (?:Reference|Citation|Label).*|Overfull \\[hv]box[^\n]*)", log_txt, re.M):
                print("   ", m.group(0))
        else:
            print(f"[OK]   {slug}.pdf ({pages:2d} pages) — 0 errors, 0 undefined/duplicate refs, 0 Overfull")

    # Clean intermediate LaTeX build files inside chapters/ so only .tex and .pdf remain
    if failures == 0:
        for ext in ("*.aux", "*.log", "*.fls", "*.fdb_latexmk", "*.out", "*.toc"):
            for fp in out_dir.glob(ext):
                fp.unlink(missing_ok=True)

    print("-" * 72)
    print(f"Built {len(summary_rows) - failures}/{len(summary_rows)} standalone chapter PDFs cleanly.")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
