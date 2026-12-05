#!/usr/bin/env python3
"""Break dense prose paragraphs (many inline formulas per sentence) into shorter paragraphs at
sentence boundaries outside math and braces. A paragraph is split only when it is dense, that is
when it carries at least 14 inline formulas and at least 2.5 of them per sentence, and each piece
is grown sentence by sentence while it stays below that density. Text is unchanged apart from the
inserted paragraph breaks."""
import pathlib, re, sys
PAPER = pathlib.Path(__file__).resolve().parent.parent
FILES = ["ch01_intro", "ch02_symmetry", "ch03_bmhv_action", "ch04_composite", "ch05_pure_sym",
         "ch06_general", "ch07_n4", "ch10_conclusion", "appendix_a_conventions", "appendix_b_two_loop"]
MAXM = 12

def nmath(s):
    return len(re.findall(r"\$[^$]+\$", s))


def nsent(s):
    return max(1, len(re.findall(r"[.!?](?:\s|$)", re.sub(r"\$[^$]*\$", "x", s))))


def dense(s):
    m = nmath(s)
    return m >= 14 and m / nsent(s) >= 2.5

def split_line(line):
    if not dense(line) or line.lstrip().startswith(("\\begin", "\\end", "\\caption", "%")):
        return line
    # candidate cut points: after '. ' at brace depth of the line start, outside $...$
    cuts, depth, inmath, i = [], 0, False, 0
    while i < len(line):
        c = line[i]
        if c == "\\" and i + 1 < len(line):
            i += 2
            continue
        if c == "$":
            inmath = not inmath
        elif not inmath and c == "{":
            depth += 1
        elif not inmath and c == "}":
            depth -= 1
        elif (not inmath and depth == 0 and c == "." and line[i + 1:i + 2] == " "
              and re.match(r"[A-Z\\]", line[i + 2:i + 3] or "x")
              and not re.search(r"(?:e\.g|i\.e|cf|Eq|eq|Fig|Sec|vs|al)$", line[max(0, i - 4):i])):
            cuts.append(i + 1)
        i += 1
    if not cuts:
        return line
    pieces, start, cnt = [], 0, 0
    last = 0
    for c in cuts + [len(line)]:
        if last > start and dense(line[start:c]):
            pieces.append(line[start:last].strip())
            start = last
        last = c
    pieces.append(line[start:].strip())
    indent = re.match(r"\s*", line).group(0)
    return ("\n\n" + indent).join(pieces) if len(pieces) > 1 else line

for name in FILES:
    p = PAPER / f"{name}.tex"
    if not p.exists():
        continue
    lines = p.read_text(encoding="utf-8").split("\n")
    out = [split_line(l) for l in lines]
    p.write_text("\n".join(out), encoding="utf-8")
