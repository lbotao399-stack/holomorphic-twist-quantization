#!/usr/bin/env python3
"""Rerun the coverage, KaTeX and link checks on a FINAL (sentence-split) reader.

usage: recheck_final.py I|II|III OUT.json
- coverage: the converter's PDF/aux comparison, recomputed against the final reader's data/document.json;
- KaTeX: every display and inline formula of the final document (throwOnError);
- links: every internal #anchor resolves in the final document; every companion-reader link resolves to a block of the
  final companion reader; companion PDF links and source links are counted.
"""
import json, re, sys, tempfile
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import tex2reader as t2r  # noqa: E402

SP = Path(__import__('os').environ.get('READER_WORK', str(Path(__file__).resolve().parent / 'work')))
DEST = Path('/Users/libotao/Documents/Codex/Reader Files')
SLUG = {'I': 'twist-paper-i-dr-reader', 'II': 'twist-paper-ii-costello-reader', 'III': 'twist-paper-iii-twist-reader'}

P, out = sys.argv[1], Path(sys.argv[2])
root = DEST / SLUG[P]
final_path = root / 'notion-reader/data/document.json'
doc = json.loads(final_path.read_text())['document']
readers = json.loads((SP / 'companion-readers.json').read_text())
paper_dir = HERE.parent / t2r.PAPERS[P][0]
with tempfile.TemporaryDirectory() as tmp:
    conv = t2r.Converter(paper_dir, P, Path(tmp), readers)
    conv.run()
    cov = t2r.coverage(conv, doc)
    plain = Path(tmp) / 'doc.json'
    plain.write_text(json.dumps(doc, ensure_ascii=False))
    kx = t2r.katex_check(plain, json.loads((SP / 'runtime.json').read_text()))
links = t2r.link_check(doc)
# companion links: base#id must exist in the companion's final reader
finals = {}
for k, slug in SLUG.items():
    f = DEST / slug / 'notion-reader/data/document.json'
    if f.exists():
        finals[k] = {b['id'] for b in json.loads(f.read_text())['document']['blocks']}
bases = {v['base']: v for v in readers.values()}
kinds, bad = Counter(), []
for b in doc['blocks']:
    for src in (b.get('source', ''), b.get('caption', '')):
        for href in re.findall(r'href="([^"]+)"', src):
            if href.startswith('#'):
                continue
            base, _, frag = href.partition('#')
            if base in bases:
                target = next(k for k, s in SLUG.items() if bases[base]['slug'] == s)
                kinds['companion-reader'] += 1
                if target in finals and frag not in finals[target]:
                    bad.append({'blockId': b['id'], 'href': href})
            elif href.endswith('.pdf') or '.pdf#' in href:
                kinds['companion-pdf'] += 1
            elif 'github.com' in href:
                kinds['github'] += 1
            else:
                kinds['other'] += 1
result = {'reader': str(root), 'blocks': len(doc['blocks']),
          'coverage': [(r['object'], r['pdfOrAux'], r['json'], r['match']) for r in cov['comparison']],
          'labelNumberMismatches': len(cov['labelNumberMismatches']),
          'katex': {'passed': kx['passed'], 'count': kx['count'], 'errors': kx['errors'][:5]},
          'links': {'internalPassed': links['passed'], 'internalMissing': links['missing'][:5], 'external': dict(kinds),
                    'companionTargetsChecked': sorted(finals), 'companionMissing': bad[:10]}}
out.write_text(json.dumps(result, ensure_ascii=False, indent=1))
print(json.dumps(result, ensure_ascii=False))
