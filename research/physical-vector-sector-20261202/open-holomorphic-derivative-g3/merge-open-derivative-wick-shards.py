#!/usr/bin/env python3
"""Sum exact Wick partitions. Keep primitive graph labels and raw color keys."""
import argparse
from collections import defaultdict
import json
from pathlib import Path
import sympy as S

def main():
    p = argparse.ArgumentParser()
    p.add_argument("output",type=Path)
    p.add_argument("inputs",nargs="+",type=Path)
    a = p.parse_args()
    merged = defaultdict(lambda:defaultdict(lambda:S.S.Zero))
    for src in a.inputs:
        for graph, row in json.loads(src.read_text()).items():
            for color, amplitude in row.items():
                merged[graph][color] += S.sympify(amplitude)
    resolved = {g:{c:str(S.expand(v)) for c,v in sorted(row.items()) if S.expand(v)}
                for g,row in sorted(merged.items())}
    a.output.write_text(json.dumps({g:r for g,r in resolved.items() if r},indent=0)+"\n")

if __name__ == "__main__":
    main()
