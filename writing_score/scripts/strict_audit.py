#!/usr/bin/env python3
"""Strict reader audit: an article-agnostic second scorer (comments C82-C86).

The 24-axis scorer (score_article.py) checks many article-specific rules and can be
satisfied by text that still leaks detail.  This audit asks four general questions of
any LaTeX manuscript and reports concrete locations:

  L  Detail leaks (35)        provenance/process talk, raw counts, verification
                              talk, forward symbols, defensive hedges, overlong asides
  M  Communication mode (30)  figure+equation >>> figure ~ equation > inline math +
                              words >> words: word walls, inline-math soup, figures
                              paired with equations, long sections without figures
  S  Story (20)               required story elements from a JSON spec (--story),
                              each told in the reader's language where it belongs
  J  Jargon placement (15)    formal-framework vocabulary kept to the designated
                              chapter(s) (--math-files) and Background Cards

Usage:
  strict_audit.py main.tex [--story story.json] [--math-files ch08_foundations]
                           [--skip-files appA,appC] [--json out.json]

Story spec (JSON list): [{"id": "...", "claim": "...", "files": ["ch03_dr"],
  "all": ["regex", ...], "window": 40}]  -- every regex in "all" must match inside
  one window of "window" consecutive source lines of the listed files.
"""
from __future__ import annotations

import argparse
import json
import pathlib
import re
import sys
from dataclasses import dataclass, field

# --------------------------------------------------------------------------- parsing


@dataclass
class Line:
    file: str
    no: int
    text: str
    env: tuple = ()


def strip_comment(s: str) -> str:
    return re.sub(r"(?<!\\)%.*", "", s)


def expand(main: pathlib.Path) -> tuple[list[Line], str]:
    out: list[Line] = []
    preamble: list[str] = []
    base = main.parent
    seen: set[pathlib.Path] = set()

    def load(p: pathlib.Path, in_doc: bool) -> bool:
        if p in seen or not p.exists():
            return in_doc
        seen.add(p)
        for i, raw in enumerate(p.read_text(encoding="utf-8", errors="replace").splitlines(), 1):
            s = strip_comment(raw)
            if not in_doc:
                preamble.append(s)
                if r"\begin{document}" in s:
                    in_doc = True
                continue
            m = re.search(r"\\(?:input|include)\{([^}]+)\}", s)
            if m:
                q = base / m.group(1)
                if q.suffix != ".tex":
                    q = q.with_suffix(".tex")
                load(q, True)
                continue
            out.append(Line(p.stem, i, s))
        return in_doc

    load(main, False)
    # environment stack
    stack: list[str] = []
    for ln in out:
        before = tuple(stack)
        for m in re.finditer(r"\\(begin|end)\{([^}]+)\}|\\\[|\\\]", ln.text):
            tok = m.group(0)
            if tok == r"\[":
                stack.append("displaymath")
            elif tok == r"\]":
                if stack and stack[-1] == "displaymath":
                    stack.pop()
            elif m.group(1) == "begin":
                stack.append(m.group(2))
            else:
                if m.group(2) in stack:
                    while stack and stack.pop() != m.group(2):
                        pass
        after = tuple(stack)
        ln.env = before if len(before) >= len(after) else after
    return out, "\n".join(preamble)


DISPLAY = {"equation", "equation*", "align", "align*", "gather", "gather*", "multline", "multline*",
           "displaymath", "eqnarray", "flalign", "flalign*", "alignat", "alignat*"}
FIGURE = {"figure", "figure*", "table", "table*", "tikzpicture", "wrapfigure"}
TABULAR = {"tabular", "tabular*", "tabularx", "longtable", "array", "tabu"}
FORMAL = {"definition", "theorem", "proposition", "lemma", "corollary", "example", "remark", "proof",
          "conjecture", "assumption"}
SKIP_ENVS = {"thebibliography", "abstract"}


def kind(ln: Line) -> str:
    envs = set(ln.env)
    if re.match(r"\s*\\(?:end\{document\}|appendix|clearpage|newpage|bibliographystyle|bibliography\{)", ln.text):
        return "skip"
    if envs & FIGURE:
        return "figure"
    if envs & DISPLAY:
        return "display"
    if envs & TABULAR:
        return "table"
    if envs & SKIP_ENVS:
        return "skip"
    return "prose"


def plain_words(s: str) -> list[str]:
    s = re.sub(r"\$[^$]*\$|\\\([^)]*\\\)", " MATH ", s)
    s = re.sub(r"\\(?:ref|eqref|cite|label|autoref|cref)\{[^}]*\}", " REF ", s)
    s = re.sub(r"\\[a-zA-Z@]+\*?", " ", s)
    s = re.sub(r"[{}\[\]~]", " ", s)
    return [w for w in re.findall(r"[A-Za-z][A-Za-z'\-]*", s)]


def inline_math_count(s: str) -> int:
    return len(re.findall(r"\$[^$]+\$|\\\(.*?\\\)", s))


@dataclass
class Para:
    file: str
    start: int
    end: int
    kind: str
    text: str
    idx0: int
    idx1: int
    ptext: str = ""


def paragraphs(lines: list[Line]) -> list[Para]:
    paras: list[Para] = []
    cur: list[int] = []

    def flush():
        if not cur:
            return
        ks = [kind(lines[i]) for i in cur]
        k = ("figure" if "figure" in ks else "display" if "display" in ks else "table" if "table" in ks
             else "skip" if 2 * sum(x == "skip" for x in ks) >= len(ks) else "prose")
        txt = "\n".join(lines[i].text for i in cur)
        ptxt = "\n".join(lines[i].text for i in cur if kind(lines[i]) == "prose")
        paras.append(Para(lines[cur[0]].file, lines[cur[0]].no, lines[cur[-1]].no, k, txt, cur[0], cur[-1], ptxt))
        cur.clear()

    for i, ln in enumerate(lines):
        if not ln.text.strip() or re.match(r"\s*\\(sub)*section\*?\{", ln.text):
            flush()
            if ln.text.strip():
                cur.append(i)
                flush()
            continue
        if cur and lines[cur[-1]].file != ln.file:
            flush()
        k_prev = kind(lines[cur[-1]]) if cur else None
        k_now = kind(ln)
        if cur and k_prev != k_now and ("figure" in (k_prev, k_now) or "table" in (k_prev, k_now)):
            flush()
        cur.append(i)
    flush()
    return paras


# --------------------------------------------------------------------------- rules

PROVENANCE = [
    (r"\b(?:verified|checked|confirmed|tested)\s+(?:numerically|symbolically|by computer|with (?:computer|code|a script))", "verification talk"),
    (r"\b(?:to|at)\s+\d+\s+(?:significant\s+)?(?:digits|decimal places)\b", "numerical precision"),
    (r"\bmachine precision\b|\bexact rational arithmetic\b|\bcomputer algebra\b|\bfloating[- ]point\b", "implementation precision"),
    (r"\bour (?:code|script|program|implementation|pipeline|engine)\b|\bthe (?:script|pipeline|harness|test suite|engine)\b", "tooling"),
    (r"\b(?:stage|lane|sprint|batch)_?\d+\b|\.py\b|\.json\b|\.nb\b|\.m\b(?=[\s,.)])", "repository names"),
    (r"\b(?:previous|earlier|old|first) (?:version|draft|attempt)\b|\bas corrected\b|\bwe (?:first )?tried\b|\bbug\b|\btypo\b", "process history"),
    (r"\b(?:audit|certificate|certified|sanity check|cross-check(?:ed)? against our)\b", "audit vocabulary"),
    (r"\bagent\b|\bprompt\b|\brubric\b|\bscor(?:e|ing) (?:axis|rubric)\b", "meta vocabulary"),
]
HEDGES = [r"\bwe (?:stress|emphasize|emphasise|remark|caution|warn)\b", r"\bit (?:is|should be) (?:important|worth) (?:to )?(?:note|stress|emphasi[sz]e)",
          r"\bnote that\b", r"\bof course\b", r"\bclearly\b", r"\bobviously\b", r"\btrivially\b", r"\bit should be noted\b",
          r"\bcareful(?:ly)?\b", r"\bsubtle(?:ty)?\b", r"\bindeed\b", r"\bin fact\b", r"\bactually\b", r"\bnaturally\b"]
COUNT_NOUNS = r"(?:components?|pairs?|classes|diagrams?|graphs?|terms?|monomials?|checks?|cases?|integrals?|coefficients?|entries|tests?|configurations?|patterns?|structures?|identities|equations|operators|channels|words|letters|vertices)"
SPELLED = r"(?:seven|eight|nine|ten|eleven|twelve|thirteen|fourteen|fifteen|sixteen|seventeen|eighteen|nineteen|twenty|thirty|forty|fifty|hundred|thousand)"

DEFAULT_JARGON = [r"\bpAQFT\b", r"\bKan complex", r"\bsimplicial\b", r"\\infty-groupoid|∞-groupoid|infinity-groupoid",
                  r"\bhomotopy transfer\b", r"\bstrong deformation retract", r"\bhomological perturbation", r"\beffective famil",
                  r"\bBogoliubov map", r"\bSt(?:ü|\\\"u|\\\"\{u\})ckelberg", r"\bprescription change", r"\bdg[- ](?:algebra|module|Lie|pair)",
                  r"L_\\infty|L_\{\\infty\}|\bL-infinity\b", r"\boperad", r"\bfactorization algebra", r"\bquasi-isomorphi",
                  r"\bmorphism of", r"\bfunctor", r"\bcolimit|\blimit of the system", r"\bsheaf|\bsheaves", r"\bcochain complex"]

STD_MACRO_BODY = re.compile(r"^\s*\\(?:mathbb|mathrm|mathcal|mathfrak|mathsf|operatorname|text|textrm|mathbf)\{[^{}]{1,3}\}\s*$")


def preamble_macros(pre: str) -> dict[str, str]:
    macros: dict[str, str] = {}
    for m in re.finditer(r"\\(?:re)?(?:newcommand|providecommand|DeclareMathOperator)\*?\{?\\([A-Za-z]+)\}?(?:\[\d\])?\{(.*)", pre):
        name, body = m.group(1), m.group(2)
        depth, j = 1, 0
        while j < len(body) and depth:
            depth += {"{": 1, "}": -1}.get(body[j], 0)
            j += 1
        macros[name] = body[: j - 1]
    return macros


DEF_CUE = re.compile(r":=|\\coloneqq|\\equiv|\\eqqcolon|=:|\b(?:denote[sd]?|define[sd]?|we write|we call|is called|let\s|set\s|be the|stands for|introduce)\b", re.I)


# --------------------------------------------------------------------------- audit


@dataclass
class Item:
    cat: str
    pts: float
    where: str
    msg: str
    sub: str = ""


@dataclass
class Report:
    items: list[Item] = field(default_factory=list)

    def add(self, cat, pts, where, msg, sub=""):
        self.items.append(Item(cat, pts, where, msg, sub))


def audit(main: pathlib.Path, story: list[dict] | None, math_files: list[str], skip_files: list[str],
          jargon: list[str], fwd_ignore: set[str]) -> tuple[dict, Report]:
    lines, pre = expand(main)
    rep = Report()
    paras = paragraphs(lines)
    body = [p for p in paras if not any(p.file.startswith(s) for s in skip_files)]
    prose = [p for p in body if p.kind == "prose"]
    prose_like = [p for p in body if p.kind in ("prose", "display") and p.ptext.strip()]

    # ---------------- L: detail leaks
    for p in prose_like:
        txt = p.ptext
        where = f"{p.file}:{p.start}"
        for pat, lab in PROVENANCE:
            for m in re.finditer(pat, txt, re.I):
                rep.add("L", 1.5, where, f"{lab}: '{m.group(0)}'", "prov")
        plain = re.sub(r"\$[^$]*\$", " ", txt)
        plain = re.sub(r"\\(?:ref|eqref|cite)\{[^}]*\}", " ", plain)
        for m in re.finditer(r"(?<![\w\\{(=^_.\-/])(\d{2,})\s+(?:[a-z\-]+\s+)?" + COUNT_NOUNS + r"\b", plain):
            rep.add("L", 1.0, where, f"raw count in prose: '{m.group(0)}' (say what the set is, not how many)", "count")
        for m in re.finditer(r"\b" + SPELLED + r"(?:[- ][A-Za-z]+){0,2}[- ]" + COUNT_NOUNS + r"\b", plain, re.I):
            rep.add("L", 0.5, where, f"enumeration-size detail: '{m.group(0)}'", "count")
        nh = sum(len(re.findall(h, plain, re.I)) for h in HEDGES)
        if nh >= 2:
            rep.add("L", 0.5 * (nh - 1), where, f"{nh} hedges/defensive cues in one paragraph", "hedge")
        for m in re.finditer(r"\\footnote\{((?:[^{}]|\{[^{}]*\})*)\}", txt):
            w = len(plain_words(m.group(1)))
            if w > 22:
                rep.add("L", 0.75, where, f"footnote aside of {w} words; put the content in the text or drop it", "aside")
        for m in re.finditer(r"\(([^()]{0,800})\)", plain):
            w = len(plain_words(m.group(1)))
            if w > 22:
                rep.add("L", 0.75, where, f"parenthetical aside of {w} words; make it a sentence or drop it", "aside")

    # counts hidden in captions and formal-block titles
    for p in body:
        for m in re.finditer(r"\\caption\{|\\begin\{(?:theorem|proposition|lemma|corollary|definition|example|remark)\}\[", p.text):
            seg = p.text[m.end(): m.end() + 400]
            seg = re.sub(r"\$[^$]*\$", " ", seg)
            for mm in re.finditer(r"\b" + SPELLED + r"(?:[- ][A-Za-z]+){0,2}[- ]" + COUNT_NOUNS + r"\b", seg, re.I):
                rep.add("L", 0.5, f"{p.file}:{p.start}", f"enumeration-size detail in caption/title: '{mm.group(0)}'", "count")

    macros = preamble_macros(pre)
    cand = {n for n, b in macros.items()
            if not STD_MACRO_BODY.match(b) and n not in fwd_ignore and len(n) > 1
            and not re.match(r"^(?:text|math|bf|it|rm|sf|tt|em|ref|cite|label|eq|fig|sec|tab|app)", n)
            and n not in {"section", "subsection", "subsubsection", "paragraph", "subparagraph", "chapter", "part",
                          "maketitle", "thanks", "footnote", "caption", "item", "emph", "url", "href"}}
    first_use: dict[str, int] = {}
    first_def: dict[str, int] = {}
    for i, ln in enumerate(lines):
        if any(ln.file.startswith(s) for s in skip_files) or "abstract" in ln.env:
            continue
        for n in cand:
            if re.search(r"\\" + n + r"(?![A-Za-z])", ln.text):
                first_use.setdefault(n, i)
                if n not in first_def and (DEF_CUE.search(ln.text) or set(ln.env) & {"definition"}):
                    first_def[n] = i
    for n, i in sorted(first_use.items(), key=lambda kv: kv[1]):
        d = first_def.get(n)
        if d is None:
            continue
        if d - i > 15:
            ln = lines[i]
            lnd = lines[d]
            rep.add("L", 1.0, f"{ln.file}:{ln.no}", f"\\{n} used before its defining line {lnd.file}:{lnd.no}", "fwd")

    # ---------------- M: communication mode
    run_words, run_start = 0, None
    walls = 0
    prev_file = None
    for p in body:
        if p.file != prev_file:
            run_words, run_start = 0, None
            prev_file = p.file
        if p.file.startswith(("ch00", "ch01", "ch10")) or p.kind == "skip":
            run_words, run_start = 0, None
            continue
        if p.kind == "prose" and not re.match(r"\s*\\(sub)*section", p.text):
            w = len(plain_words(p.text))
            if run_start is None:
                run_start = p
            run_words += w
            if run_words >= 380:
                walls += 1
                rep.add("M", 1.5, f"{run_start.file}:{run_start.start}-{p.end}",
                        f"word wall: {run_words} words of prose with no display equation or figure", "wall")
                run_words, run_start = 0, None
        elif p.kind in ("display", "figure", "table") or re.search(r"\\begin\{(?:definition|theorem|proposition|lemma|corollary|example)\}", p.text):
            run_words, run_start = 0, None
    for p in prose:
        nm = inline_math_count(p.text)
        sents = max(1, len(re.findall(r"[.!?](?:\s|$)", re.sub(r"\$[^$]*\$", "x", p.text))))
        if nm >= 14 and nm / sents >= 2.5:
            rep.add("M", 0.75, f"{p.file}:{p.start}", f"inline-math soup ({nm} inline formulas, {nm / sents:.1f} per sentence); promote the key relation to a display", "soup")
    figs = [p for p in body if p.kind == "figure" and "\\caption" in p.text]
    disp_idx = [p.idx0 for p in body if p.kind == "display"]
    paired = 0
    for f in figs:
        near = any(abs(d - f.idx0) <= 18 or abs(d - f.idx1) <= 18 for d in disp_idx)
        cites_eq = "\\eqref" in f.text or re.search(r"\$[^$]*[=\\][^$]*\$", f.text)
        if near and cites_eq:
            paired += 1
    if figs:
        frac = paired / len(figs)
        if frac < 0.6:
            rep.add("M", round(6 * (0.6 - frac) / 0.6, 2), "global",
                    f"{paired}/{len(figs)} figures paired with an equation (target 60%): put the formula the figure explains next to it and in the caption", "pair")
    flen: dict[str, int] = {}
    ffig: dict[str, int] = {}
    for ln in lines:
        if any(ln.file.startswith(s) for s in skip_files):
            continue
        flen[ln.file] = flen.get(ln.file, 0) + 1
    for f in figs:
        ffig[f.file] = ffig.get(f.file, 0) + 1
    for fn, n in flen.items():
        if n >= 250 and ffig.get(fn, 0) == 0 and not fn.startswith(("ch00", "ch01", "ch10")):
            rep.add("M", 2.0, fn, f"{n} source lines without a single figure", "cover")
        elif n >= 600 and ffig.get(fn, 0) < n // 400:
            rep.add("M", 1.0, fn, f"{n} source lines with {ffig.get(fn, 0)} figures (target one per 400 lines)", "cover")

    # ---------------- S: story
    story_score = None
    if story:
        ok = 0
        for el in story:
            files = el.get("files") or [None]
            win = int(el.get("window", 40))
            pats = [re.compile(x, re.I | re.S) for x in el["all"]]
            found = False
            for fpref in files:
                sel = [ln for ln in lines if fpref is None or ln.file.startswith(fpref)]
                for s in range(0, max(1, len(sel) - 1), max(1, win // 4)):
                    chunk = "\n".join(x.text for x in sel[s:s + win])
                    if all(p.search(chunk) for p in pats):
                        found = True
                        break
                if found:
                    break
            if found:
                ok += 1
            else:
                rep.add("S", 20.0 / len(story), el.get("files", ["anywhere"])[0] or "anywhere",
                        f"story element missing: [{el['id']}] {el['claim']}")
        story_score = 20.0 * ok / len(story)

    # ---------------- J: jargon placement
    jpat = [re.compile(j, re.I) for j in jargon]
    for p in prose:
        if any(p.file.startswith(m) for m in math_files):
            continue
        if "Background Card" in p.text or "summaryblock" in set(lines[p.idx0].env):
            continue
        hits = [m.group(0) for jp in jpat for m in jp.finditer(p.text)]
        if len(hits) >= 2:
            rep.add("J", 1.0 if len(hits) < 4 else 2.0, f"{p.file}:{p.start}",
                    f"formal-framework vocabulary outside the foundations chapter: {', '.join(sorted(set(hits)))}")

    caps = {"L": 35.0, "M": 30.0, "S": 20.0, "J": 15.0}
    scores = {}
    for c, cap in caps.items():
        if c == "S" and story_score is not None:
            scores[c] = round(story_score, 2)
            continue
        if c == "S":
            scores[c] = None
            continue
        ded = 0.0
        subs = {it.sub for it in rep.items if it.cat == c}
        for sb in subs:
            dsub = sum(it.pts for it in rep.items if it.cat == c and it.sub == sb)
            ded += min(dsub, SUBCAPS.get((c, sb), cap))
        scores[c] = round(max(0.0, cap - ded), 2)
    have = {c: v for c, v in scores.items() if v is not None}
    total = sum(have.values()) * 100.0 / sum(caps[c] for c in have)
    return {"total": round(total, 1), "categories": scores, "n_items": len(rep.items)}, rep


SUBCAPS = {("L", "prov"): 35.0, ("L", "count"): 6.0, ("L", "hedge"): 6.0, ("L", "aside"): 4.0, ("L", "fwd"): 12.0,
           ("M", "wall"): 12.0, ("M", "soup"): 8.0, ("M", "pair"): 6.0, ("M", "cover"): 4.0, ("J", ""): 15.0}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("main_tex", type=pathlib.Path)
    ap.add_argument("--story", type=pathlib.Path)
    ap.add_argument("--math-files", default="", help="comma-separated file-stem prefixes where formal vocabulary belongs")
    ap.add_argument("--skip-files", default="", help="comma-separated file-stem prefixes to skip (e.g. conventions appendix)")
    ap.add_argument("--jargon", type=pathlib.Path, help="JSON list of regexes replacing the default jargon list")
    ap.add_argument("--fwd-ignore", default="", help="comma-separated macro names exempt from the forward-use check")
    ap.add_argument("--json", type=pathlib.Path)
    ap.add_argument("--max-items", type=int, default=400)
    a = ap.parse_args()
    story = json.loads(a.story.read_text()) if a.story else None
    jargon = json.loads(a.jargon.read_text()) if a.jargon else DEFAULT_JARGON
    split = lambda s: [x.strip() for x in s.split(",") if x.strip()]
    res, rep = audit(a.main_tex, story, split(a.math_files), split(a.skip_files), jargon, set(split(a.fwd_ignore)))
    names = {"L": "Detail leaks", "M": "Communication mode", "S": "Story", "J": "Jargon placement"}
    caps = {"L": 35, "M": 30, "S": 20, "J": 15}
    print("=" * 78)
    print(f"STRICT READER AUDIT: {res['total']:.1f} / 100   ({res['n_items']} findings)")
    print("=" * 78)
    for c, v in res["categories"].items():
        print(f"  [{c}] {names[c]:<20} " + ("not scored (no --story)" if v is None else f"{v:5.1f} / {caps[c]}"))
    print("-" * 78)
    for it in sorted(rep.items, key=lambda x: (x.cat, -x.pts))[: a.max_items]:
        print(f"  [{it.cat} -{it.pts:.2f}] {it.where}: {it.msg}")
    if a.json:
        a.json.write_text(json.dumps({**res, "items": [it.__dict__ for it in rep.items]}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
