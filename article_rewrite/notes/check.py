#!/usr/bin/env python3
"""Integration checks for the rewrite: banned tokens, Euclidean count, duplicate labels, leaks of internal names."""
import re, glob, sys, collections
files = ["ch00_abstract.tex","ch01_intro.tex","ch02_symmetry.tex","ch03_dr.tex","ch04_costello.tex","ch05_twist_map.tex",
         "ch06_one_loop.tex","ch07_all_loop.tex","ch07c_deformations.tex","ch07a_workflow.tex","ch07b_two_loop.tex","ch08_foundations.tex","ch08a_brackets.tex","ch08b_ring.tex","ch09_n4.tex","ch10_conclusion.tex",
         "appendix_a_conventions.tex","appendix_b_two_loop.tex","appendix_c_enumeration.tex","appendix_d_graphs.tex"]
banned = [r"\\sim\b", r"\\approx\b", r"\\propto\b", r"\bonly\b", r"\bdoes not\b", r"\bdo not\b", r"proportional to", r"\*\*",
          r"\buntwisted\b", r"FeynArts|FormCalc|FeynCalc|QGRAF|Mathematica\b|SymPy|Maple|Python",
          r"stage\d|\.py\b|\.json\b|\bengine\b", r"physics-first|problem-first|front-door|non-defensive|In-Situ",
          r"antifield-independent", r"Euclidean BV|Euclidean QME"]
labels = collections.defaultdict(list); eu = 0
for f in files:
    try: s = open(f).read()
    except FileNotFoundError: print(f"MISSING {f}"); continue
    body = "\n".join(l for l in s.splitlines() if not l.lstrip().startswith("%"))
    # Hyperlink captions are printed in the article. Their target URLs are PDF metadata.
    body = re.sub(r"(?<=\\href\{)https?://[^{}\n]*(?=\})", lambda m: " " * len(m[0]), body)
    for pat in banned:
        for m in re.finditer(pat, body, flags=re.I if pat.startswith(r"\b") else 0):
            ln = body[:m.start()].count("\n")+1
            print(f"{f}:{ln}: banned '{m.group(0)}': {body.splitlines()[ln-1][max(0,m.start()-body.rfind(chr(10),0,m.start())-60):][:140]}")
    eu += len(re.findall(r"Euclidean", body))
    for m in re.finditer(r"\\label\{([^}]*)\}", body): labels[m.group(1)].append(f)
print("Euclidean count:", eu)
for k, v in labels.items():
    if len(v) > 1: print("DUPLICATE label", k, v)
