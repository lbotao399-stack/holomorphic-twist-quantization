#!/usr/bin/env python3
"""Check the label contract of CONTRACT.md against the section files: every contract label defined exactly once,
every \\ref/\\eqref target defined somewhere, and no hat on BV-completed letters (\\hat f, \\hat\\psi, \\hat s)."""
import re, sys
from pathlib import Path
here = Path(__file__).resolve().parent
secs = sorted((here / 'sections').glob('s*.tex'))
src = {p.name: p.read_text() for p in secs}
defs = {}
for n, t in src.items():
    for l in re.findall(r'\\label\{([^}]+)\}', t):
        defs.setdefault(l, []).append(n)
contract = re.findall(r'`((?:ax|def|thm|prop|lem|calc|eq|cor):[a-z0-9-]+)`', (here / 'CONTRACT.md').read_text())
# Labels the contract names as pointers into Paper I resolve against Paper I's aux file.
paper1_aux = here.parent / 'I_dr_axiomatic' / 'main.aux'
paper1 = set(re.findall(r'\\newlabel\{([^}]+)\}', paper1_aux.read_text())) if paper1_aux.exists() else set()
bad = 0
for l in sorted(set(contract)):
    if l not in defs and l not in paper1:
        print('MISSING contract label', l); bad += 1
for l, w in defs.items():
    if len(w) > 1:
        print('DUPLICATE', l, w); bad += 1
for n, t in src.items():
    for l in re.findall(r'\\(?:eq)?ref\{([^}]+)\}', t):
        if l not in defs:
            print('UNDEFINED', l, 'in', n); bad += 1
    for m in re.finditer(r'\\(?:wide)?hat\s*\{?\s*(f|\\psi|s)\b', t):
        print('HAT on letter', repr(m.group(0)), 'in', n); bad += 1
print('label check:', 'clean' if not bad else f'{bad} issue(s)')
