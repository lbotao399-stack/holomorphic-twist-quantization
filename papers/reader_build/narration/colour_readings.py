#!/usr/bin/env python3
"""Source-keyed formula readings for formulas that carry the papers' crimson highlight.

The papers mark gauge-path-dependent factors with \\hchg{...}, rendered as \\textcolor{#a3271f}{...}.  The reader's
automatic reading (speech-rule-engine) speaks the colour value ("#a3271f t").  For every such formula this writes an
entry of authoring/formula-readings.json whose text is the reader's own automatic reading of the SAME formula with the
colour wrapper removed (nothing else changes); the equation-number announcement is left to the planner.

usage: colour_readings.py READER_PROJECT_ROOT [--check-only]
Writes READER_PROJECT_ROOT/notion-reader/authoring/formula-readings.json (merging existing entries) and verifies,
through the reader's planner, that no planned speech of any block still contains the colour value.
"""
import hashlib, json, os, re, subprocess, sys
from pathlib import Path

NODE_DIR = '/Users/libotao/.cache/codex-runtimes/codex-primary-runtime/dependencies/node'
ENV = dict(os.environ, PATH=NODE_DIR + '/bin:' + os.environ['PATH'],
           NODE_PATH=NODE_DIR + '/node_modules:' + str(Path.home() / 'Library/Application Support/AcademicAudio/ReaderDependencies/node_modules'))
INLINE = re.compile(r'\$`([\s\S]*?)`\$|\$\$([\s\S]*?)\$\$|\\\[([\s\S]*?)\\\]|\\\(([\s\S]*?)\\\)|\$([^$]+)\$')
COLOUR = re.compile(r'\\textcolor\{#[0-9a-fA-F]{6}\}\{')


def group_end(tex, start):
    depth = 0; i = start
    while i < len(tex):
        c = tex[i]
        if c == '\\':
            i += 2; continue
        if c == '{':
            depth += 1
        elif c == '}':
            depth -= 1
            if depth == 0:
                return i
        i += 1
    raise ValueError('unbalanced colour group')


def uncolour(tex):
    while True:
        m = COLOUR.search(tex)
        if not m:
            return tex
        open_ = m.end() - 1; close = group_end(tex, open_)
        tex = tex[:m.start()] + '{' + tex[open_ + 1:close] + '}' + tex[close + 1:]


def strip_tag(tex):
    m = re.search(r'\\tag\*?\s*\{', tex)
    if not m:
        return tex
    close = group_end(tex, m.end() - 1)
    return tex[:m.start()] + tex[close + 1:]


def formulas(doc):
    out = []
    for b in doc['blocks']:
        if b['type'] == 'equation':
            out.append(b['source'].strip())
        else:
            src = (b.get('caption') or b.get('alt') or '') if b['type'] == 'image' else b.get('source', '')
            for m in INLINE.finditer(src):
                out.append(next(g for g in m.groups() if g is not None).strip())
    return out


def plan(root, blocks):
    p = subprocess.run([NODE_DIR + '/bin/node', str(root / 'notion-reader/authoring/speech_plan.cjs')],
                       input=''.join(json.dumps({'block': b, 'language': 'en-US'}) + '\n' for b in blocks),
                       capture_output=True, text=True, env=ENV, cwd=str(root / 'notion-reader'))
    res = [json.loads(line) for line in p.stdout.splitlines()]
    if len(res) != len(blocks):
        raise SystemExit('planner failed: ' + p.stderr[-800:])
    return res


def main():
    root = Path(sys.argv[1]).resolve()
    doc = json.loads((root / 'notion-reader/data/document.json').read_text())['document']
    coloured = sorted({t for t in formulas(doc) if COLOUR.search(t)})
    path = root / 'notion-reader/authoring/formula-readings.json'
    readings = json.loads(path.read_text()) if path.exists() else {}
    if '--check-only' not in sys.argv and coloured:
        # read the uncoloured twin exactly as the planner would, then drop the planner's own number prefix
        res = plan(root, [{'id': 'x', 'type': 'equation', 'source': uncolour(t)} for t in coloured])
        for t, r in zip(coloured, res):
            if not r['ok'] or re.search(r'#?[0-9a-f]{6}\b', r['speech']):
                raise SystemExit(f'cannot read uncoloured formula: {t[:120]} -> {r}')
            text = r['speech']
            if strip_tag(t) != t:
                if not text.startswith('Equation ') or '. ' not in text:
                    raise SystemExit(f'unexpected prefix: {text[:80]}')
                text = text.split('. ', 1)[1]
            readings['f' + hashlib.sha256(t.encode()).hexdigest()[:12]] = text
        path.write_text(json.dumps(readings, ensure_ascii=False, indent=1) + '\n')
    # verification over the whole document: no block's planned speech contains a colour value
    blocks = [b for b in doc['blocks'] if b['type'] in ('paragraph', 'heading', 'callout', 'equation', 'table', 'image')]
    res = plan(root, blocks)
    bad = [b['id'] for b, r in zip(blocks, res) if r.get('ok') and re.search(r'a3271f|#[0-9a-f]{6}', r['speech'], re.I)]
    errors = [b['id'] for b, r in zip(blocks, res) if not r.get('ok')]
    # equality check: coloured display equations read exactly as their uncoloured twins (prefix included)
    eqs = [b for b in doc['blocks'] if b['type'] == 'equation' and COLOUR.search(b['source'])]
    a = plan(root, eqs); b2 = plan(root, [dict(b, source=uncolour(b['source'])) for b in eqs])
    mismatch = [e['id'] for e, x, y in zip(eqs, a, b2) if x.get('speech') != y.get('speech')]
    print(json.dumps({'root': str(root), 'colouredFormulas': len(coloured), 'readingsEntries': len(readings),
                      'blocksPlanned': len(blocks), 'plannerErrors': errors, 'blocksStillSpeakingColour': bad,
                      'colouredDisplays': len(eqs), 'displayReadingMismatches': mismatch}))


if __name__ == '__main__':
    main()
