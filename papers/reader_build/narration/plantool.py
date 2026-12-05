#!/usr/bin/env python3
"""Narration-plan authoring helper for the three companion-paper readers.

Light-weight (pure Python, no node, no servers) except `assemble`, which runs the
skill's official validator once (one node subprocess at a time).

  plantool.py select                      write selection.json (planned block ids per paper)
  plantool.py list P                      list the selected ids of paper P (I|II|III) by kind
  plantool.py brief P ID [ID ...]         print everything needed to author plans for the ids
  plantool.py grid P ID OUT.png           figure with a labelled 10% grid (for rect targets)
  plantool.py crop P ID x y w h OUT.png   crop a normalized rectangle (to verify a rect)
  plantool.py check P FILE.json           light checks of an authored file
  plantool.py narration P ID [ID ...]     spoken text only (reviewer reconstruction step)
  plantool.py plan P ID [ID ...]          coverage, segments and resolved targets
  plantool.py overlay P ID OUT.png        all rects of a figure plan drawn and numbered by segment
  plantool.py changed P PART              segments changed since the reviewed snapshot
  plantool.py assemble P                  merge authored/P.*.json -> plans + dispositions, run validator
"""
from __future__ import annotations
import hashlib, html, json, os, re, subprocess, sys
from html.parser import HTMLParser
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
SP = Path(os.environ.get('READER_WORK', str(Path(__file__).resolve().parent.parent / 'work')))
FOLDER = {'I': 'I_dr', 'II': 'II_costello', 'III': 'III_twist'}
PIL_PY = str(Path.home() / 'Library/Application Support/AcademicAudio/BanGDream/bangdream-runtime/.venv/bin/python')
BLOB = 'https://github.com/lbotao399-stack/holomorphic-twist-quantization/blob/main/'
AUTHORED = HERE / 'authored'
SEL = HERE / 'selection.json'


def sha(s: str) -> str:
    return hashlib.sha256(s.encode()).hexdigest()


def load(P):
    f = FOLDER[P]
    root = SP / f'build_{f}'
    doc = json.loads((root / 'notion-reader/data/document.json').read_text())['document']
    inv = json.loads((root / 'notion-reader/source/narration-review-needed.json').read_text())['items']
    direct = json.loads((SP / f'direct_{f}.json').read_text())
    return doc, inv, direct, SP / f / 'figures'


def tags(tex):
    return re.findall(r'\\tag\*?\{([^}]*)\}', tex)


ONES = 'zero one two three four five six seven eight nine ten eleven twelve thirteen fourteen fifteen sixteen seventeen eighteen nineteen'.split()
TENS = {2: 'twenty', 3: 'thirty', 4: 'forty', 5: 'fifty', 6: 'sixty', 7: 'seventy', 8: 'eighty', 9: 'ninety'}


def number_words(n: int) -> str:
    if n < 20:
        return ONES[n]
    if n < 100:
        return TENS[n // 10] + ('' if n % 10 == 0 else '-' + ONES[n % 10])
    raise ValueError(n)


def spoken_tag(tag: str) -> str:
    """'4.12' -> 'four point twelve', 'A.3' -> 'A point three'."""
    parts = []
    for p in tag.split('.'):
        parts.append(number_words(int(p)) if p.isdigit() else p)
    return ' point '.join(parts)


def aligned_lines(tex):
    t = re.sub(r'\\begin\{(pmatrix|bmatrix|matrix|cases|smallmatrix|array|vmatrix)\}.*?\\end\{\1\}', 'M', tex, flags=re.S)
    t = re.sub(r'\\substack\{[^{}]*\}', 'S', t)
    return t.count('\\\\') + 1


def is_multiline(tex):
    return bool(re.search(r'\\begin\{(aligned|align|gathered|split|multline|alignedat)', tex)) and aligned_lines(tex) >= 2


def select():
    out = {'criterion': {
        'equation': 'every display with at least two aligned lines (aligned/align/gathered/split/multline environments; '
                    'matrix, cases and substack rows not counted); this contains all multi-tag blocks and every display whose '
                    'automatic direct reading reaches 300 words. All other displays are single-line and are read directly.',
        'table': 'every table', 'image': 'every figure', 'paragraph': 'paragraphs carrying an inline source image (pictogram)'}}
    for P in FOLDER:
        doc, inv, direct, _ = load(P)
        B = {b['id']: b for b in doc['blocks']}
        sel = {'equation': [], 'table': [], 'image': [], 'paragraph': []}
        for b in doc['blocks']:
            if b['type'] == 'equation' and is_multiline(b['source']):
                sel['equation'].append(b['id'])
            elif b['type'] in ('table', 'image'):
                sel[b['type']].append(b['id'])
        for i in inv:
            if i['type'] in ('paragraph', 'callout') and 'inline_source_image' in i['reasons']:
                sel['paragraph'].append(i['blockId'])
        inv_ids = {i['blockId'] for i in inv}
        missing = [x for k in sel for x in sel[k] if x not in inv_ids]
        if missing:
            print(P, 'selected but not in inventory:', missing)
        out[P] = sel
        print(P, {k: len(v) for k, v in sel.items()})
    SEL.write_text(json.dumps(out, indent=1))


def selection(P):
    return json.loads(SEL.read_text())[P]


class Cells(HTMLParser):
    def __init__(self):
        super().__init__(); self.rows = []; self.cur = None; self.cell = None
    def handle_starttag(self, tag, attrs):
        if tag == 'tr':
            self.rows.append([]); self.cur = self.rows[-1]
        elif tag in ('td', 'th') and self.cur is not None:
            self.cell = []; self.cur.append(self.cell)
        elif tag == 'img' and self.cell is not None:
            a = dict(attrs); self.cell.append('[pictogram: %s]' % a.get('alt', ''))
    def handle_endtag(self, tag):
        if tag == 'tr':
            self.cur = None
        elif tag in ('td', 'th'):
            self.cell = None
    def handle_data(self, data):
        if self.cell is not None:
            self.cell.append(data)


def table_cells(source):
    # protect inline math from the HTML parser ('<' inside $...$)
    math = []
    def keep(m):
        math.append(m.group(0)); return f'\x00{len(math)-1}\x00'
    prot = re.sub(r'\$[^$]*\$', keep, source)
    p = Cells(); p.feed(prot)
    rows = []
    for r in p.rows:
        row = []
        for c in r:
            text = ''.join(c)
            text = re.sub(r'\x00(\d+)\x00', lambda m: math[int(m.group(1))], text)
            row.append(html.unescape(re.sub(r'\s+', ' ', text)).strip())
        rows.append(row)
    return rows


def source_excerpt(url, before=25, after=25):
    m = re.match(re.escape(BLOB) + r'(.+)#L(\d+)', url or '')
    if not m:
        return None, ''
    path = REPO / m.group(1); line = int(m.group(2))
    if not path.exists():
        return str(path), '(missing)'
    lines = path.read_text().splitlines()
    lo, hi = max(0, line - 1 - before), min(len(lines), line - 1 + after)
    return f'{path}:{line}', '\n'.join(f'{k+1:5d}| {lines[k]}' for k in range(lo, hi))


def image_file(b, figs):
    im = b.get('image')
    ref = im if isinstance(im, str) else (im.get('src') or b['source']) if isinstance(im, dict) else b['source']
    return figs / ref.split('figures/', 1)[1]


def png_size(path):
    data = Path(path).read_bytes()[:32]
    return int.from_bytes(data[16:20], 'big'), int.from_bytes(data[20:24], 'big')


def brief(P, ids):
    doc, inv, direct, figs = load(P)
    blocks = doc['blocks']; idx = {b['id']: k for k, b in enumerate(blocks)}
    for bid in ids:
        k = idx[bid]; b = blocks[k]
        print('=' * 100); print(f'BLOCK {bid}  type={b["type"]}  position={k}')
        loc, ex = source_excerpt(b.get('sourceBlockUrl'))
        print('LaTeX source location:', loc)
        if b['type'] == 'equation':
            t = tags(b['source'])
            print('tags:', t, '-> announce:', ['Equation ' + spoken_tag(x) + '.' for x in t] or 'UNNUMBERED (no announcement)')
            print('aligned lines:', aligned_lines(b['source']))
            print('--- block.source (exact; tex targets must be exact substrings of this) ---')
            print(b['source'])
            print('--- lines split at \\\\ (for choosing per-line tex targets) ---')
            for n, line in enumerate(b['source'].split('\\\\')):
                print(f'[line {n}] {line.strip()}')
            d = direct.get(bid)
            if d:
                print(f'--- automatic direct reading ({d["words"]} words; reference only, often verbose) ---')
                print(d['speech'][:700] + ('...' if len(d['speech']) > 700 else ''))
        elif b['type'] == 'table':
            rows = table_cells(b['source'])
            print('rendered shape (cells per row, header row = row 0):', [len(r) for r in rows])
            for r, row in enumerate(rows):
                for c, cell in enumerate(row):
                    print(f'  r{r}c{c}: {cell}')
        elif b['type'] == 'image':
            f = image_file(b, figs); w, h = png_size(f)
            print('image file:', f, f'({w}x{h} px)'); print('alt:', repr((b.get('image') or {}).get('alt') or b.get('alt') or ''))
            print('caption:', b.get('caption'))
        else:
            print('--- block.source ---'); print(b['source'])
        print('--- neighbouring reader blocks (candidate context ids) ---')
        for j in list(range(max(0, k - 3), k)) + list(range(k + 1, min(len(blocks), k + 3))):
            nb = blocks[j]; s = nb['source'] if nb['type'] != 'image' else (nb.get('caption') or '')
            print(f'  [{j - k:+d}] {nb["id"]} ({nb["type"]}): {s[:500]}')
        print('--- LaTeX source excerpt ---'); print(ex)


def pil(script, *args):
    r = subprocess.run([PIL_PY, '-I', '-c', script, *map(str, args)], capture_output=True, text=True)
    if r.returncode:
        sys.exit(r.stderr)
    print(r.stdout.strip())


GRID = r'''
import sys
from PIL import Image, ImageDraw
src, out = sys.argv[1], sys.argv[2]
base = Image.open(src).convert('RGBA'); W, H = base.size
lay = Image.new('RGBA', base.size, (0, 0, 0, 0)); d = ImageDraw.Draw(lay)
for i in range(1, 20):
    x = round(W * i / 20); y = round(H * i / 20)
    a = 110 if i % 2 == 0 else 45
    d.line([(x, 0), (x, H)], fill=(0, 110, 255, a), width=1)
    d.line([(0, y), (W, y)], fill=(0, 110, 255, a), width=1)
    if i % 2 == 0:
        d.text((x + 2, 1), f'{i/20:.1f}', fill=(230, 0, 0, 255)); d.text((1, y + 1), f'{i/20:.1f}', fill=(230, 0, 0, 255))
Image.alpha_composite(base, lay).convert('RGB').save(out); print('grid', W, H, out)
'''
CROP = r'''
import sys
from PIL import Image, ImageDraw
src, out = sys.argv[1], sys.argv[2]; x, y, w, h = map(float, sys.argv[3:7])
im = Image.open(src).convert('RGB'); W, H = im.size
box = (round(x * W), round(y * H), round((x + w) * W), round((y + h) * H))
im.crop(box).save(out)
full = im.copy(); ImageDraw.Draw(full).rectangle(box, outline=(220, 0, 0), width=4)
full.save(out.replace('.png', '-context.png')); print('crop', box, out, out.replace('.png', '-context.png'))
'''


def grid(P, bid, out):
    doc, _, _, figs = load(P)
    b = next(b for b in doc['blocks'] if b['id'] == bid)
    pil(GRID, image_file(b, figs), out)


def crop(P, bid, x, y, w, h, out):
    doc, _, _, figs = load(P)
    b = next(b for b in doc['blocks'] if b['id'] == bid)
    pil(CROP, image_file(b, figs), out, x, y, w, h)


def check_plan(P, plan, B, sel_ids):
    errs, warns = [], []
    bid = plan.get('blockId'); b = B.get(bid)
    if b is None:
        return [f'{bid}: unknown block'], []
    if bid not in sel_ids:
        warns.append(f'{bid}: not in the selection for paper {P}')
    if not isinstance(plan.get('coverage'), str) or len(plan['coverage']) < 20:
        errs.append(f'{bid}: coverage must be a truthful sentence (string)')
    for c in plan.get('context', []):
        if c not in B:
            errs.append(f'{bid}: context id {c} not found')
    segs = plan.get('segments') or []
    if not segs:
        errs.append(f'{bid}: no segments')
    texts = []
    for i, s in enumerate(segs):
        t = s.get('text', '')
        if not t.strip():
            errs.append(f'{bid}/{i}: empty text')
        if re.search(r'[\\$^_{}<>]', t):
            errs.append(f'{bid}/{i}: text contains TeX/markup characters: {t[:80]!r}')
        if len(t) > 300:
            warns.append(f'{bid}/{i}: segment longer than 300 characters ({len(t)})')
        texts.append(t)
        tg = s.get('targets')
        if not isinstance(tg, list):
            errs.append(f'{bid}/{i}: targets must be a list'); continue
        if b['type'] in ('paragraph', 'heading', 'callout'):
            if tg:
                errs.append(f'{bid}/{i}: paragraph plans require targets: []')
            continue
        if not tg:
            warns.append(f'{bid}/{i}: segment without a highlight target')
        for t2 in tg:
            if b['type'] == 'equation':
                if set(t2) != {'tex'} or not t2['tex'] or t2['tex'] not in b['source']:
                    errs.append(f'{bid}/{i}: tex target not an exact substring: {str(t2)[:120]}')
            elif b['type'] == 'table':
                rows = table_cells(b['source'])
                r, c = t2.get('row'), t2.get('col')
                if set(t2) != {'row', 'col'} or type(r) is not int or type(c) is not int or not (0 <= r < len(rows)) or not (0 <= c < len(rows[r])):
                    errs.append(f'{bid}/{i}: table target outside rendered cells: {t2}')
            elif b['type'] == 'image':
                rect = t2.get('rect'); lab = t2.get('label')
                ok = isinstance(rect, list) and len(rect) == 4 and all(isinstance(v, (int, float)) for v in rect)
                if ok:
                    x, y, w, h = rect; ok = x >= 0 and y >= 0 and w > 0 and h > 0 and x + w <= 1 + 1e-9 and y + h <= 1 + 1e-9
                if not ok or not isinstance(lab, str) or not lab.strip() or set(t2) != {'rect', 'label'}:
                    errs.append(f'{bid}/{i}: bad image target {t2}')
    if b['type'] == 'equation':
        t = tags(b['source'])
        if t:
            first = 'Equation ' + spoken_tag(t[0]) + '.'
            if not texts or not texts[0].startswith(first):
                errs.append(f'{bid}: first segment must start with "{first}"')
            joined = '\n'.join(texts); pos = 0
            for x in t:
                ann = 'Equation ' + spoken_tag(x) + '.'
                p = joined.find(ann, pos)
                if p < 0:
                    errs.append(f'{bid}: missing (or out-of-order) announcement "{ann}"')
                else:
                    pos = p + len(ann)
        elif texts and texts[0].startswith('Equation '):
            errs.append(f'{bid}: unnumbered display must not announce an equation number')
    return errs, warns


def check(P, file):
    doc, _, _, _ = load(P)
    B = {b['id']: b for b in doc['blocks']}
    sel = selection(P); sel_ids = {x for v in sel.values() for x in v}
    data = json.loads(Path(file).read_text())
    nerr = 0
    seen = set()
    for plan in data['plans']:
        if plan.get('blockId') in seen:
            print('ERROR duplicate', plan.get('blockId')); nerr += 1
        seen.add(plan.get('blockId'))
        e, w = check_plan(P, plan, B, sel_ids)
        for x in e:
            print('ERROR', x)
        for x in w:
            print('warn ', x)
        nerr += len(e)
    print(f'{file}: {len(data["plans"])} plans, {nerr} errors')
    return nerr


def assemble(P):
    doc, inv, direct, figs = load(P)
    B = {b['id']: b for b in doc['blocks']}
    sel = selection(P); sel_ids = {x for v in sel.values() for x in v}
    plans = []; seen = set()
    for f in sorted(AUTHORED.glob(f'{P}.*.json')):
        for p in json.loads(f.read_text())['plans']:
            bid = p['blockId']
            if bid in seen:
                sys.exit(f'duplicate plan {bid} ({f.name})')
            seen.add(bid)
            e, _ = check_plan(P, p, B, sel_ids)
            if e:
                sys.exit('\n'.join(e))
            b = B[bid]
            out = {'reviewed': True, 'blockId': bid, 'type': b['type'],
                   'sourceSha256': sha(b['source']), 'originalSpeechOverrideSha256': sha(b.get('speechOverride') or ''),
                   'context': [{'blockId': c, 'sourceSha256': sha(B[c]['source'])} for c in p.get('context', [])],
                   'language': 'en-US', 'coverage': p['coverage'],
                   'segments': [{'text': s['text'].strip(), 'targets': s['targets']} for s in p['segments']]}
            if b['type'] == 'image':
                im = b.get('image'); alt = (im.get('alt') if isinstance(im, dict) else None) or b.get('alt') or ''
                out['imageSha256'] = hashlib.sha256(image_file(b, figs).read_bytes()).hexdigest()
                out['captionSha256'] = sha(b.get('caption') or ''); out['altSha256'] = sha(alt)
            plans.append(out)
    order = {b['id']: k for k, b in enumerate(doc['blocks'])}
    plans.sort(key=lambda p: order[p['blockId']])
    missing = sorted(sel_ids - seen, key=order.get)
    value = {'version': 1, 'plans': plans}
    f = FOLDER[P]
    (SP / f'plans_{f}.json').write_text(json.dumps(value, ensure_ascii=False, indent=1))
    items = []
    for i in inv:
        bid = i['blockId']; b = B[bid]
        if bid in seen:
            items.append({'blockId': bid, 'type': b['type'], 'disposition': 'guided-plan',
                          'rationale': 'Covered by source-bound reviewed plan in app/narration-plans.json'})
        elif b['type'] == 'equation':
            t = tags(b['source'])
            items.append({'blockId': bid, 'type': 'equation', 'disposition': 'direct-symbol-reading',
                          'rationale': 'Single-line display without aligned rows; read directly in natural mathematical speech%s (automatic reading %d words)'
                                       % (', announced first as Equation ' + spoken_tag(t[0]) if t else ', unnumbered', direct.get(bid, {}).get('words', 0))})
        elif b['type'] in ('paragraph', 'callout'):
            items.append({'blockId': bid, 'type': b['type'], 'disposition': 'direct-symbol-reading',
                          'rationale': 'Prose %s whose inline formulas are short; read directly in natural mathematical speech in source order' % b['type']})
        else:
            items.append({'blockId': bid, 'type': b['type'], 'disposition': 'UNPLANNED', 'rationale': 'missing plan'})
    disp = {'version': 1, 'items': items}
    (SP / f'dispositions_{f}.json').write_text(json.dumps(disp, ensure_ascii=False, indent=1))
    from collections import Counter
    print(P, 'plans', len(plans), Counter(p['type'] for p in plans), 'missing selected', missing)
    print(P, 'dispositions', Counter((x['type'], x['disposition']) for x in items))
    # official validator (one node subprocess at a time)
    sys.path.insert(0, str(Path.home() / '.codex/skills/academic-audio-lecture/scripts'))
    import reader_validation
    runtime = json.loads((SP / 'runtime.json').read_text())
    res = reader_validation.validate_plans(doc, value, runtime, figs)
    print(P, 'official validate_plans:', {k: v for k, v in res.items() if k != 'errors'}, res['errors'][:20])


def authored_plan(P, bid):
    for f in sorted(AUTHORED.glob(f'{P}.*.json')):
        for p in json.loads(f.read_text())['plans']:
            if p['blockId'] == bid:
                return p
    sys.exit(f'no authored plan for {bid}')


def narration(P, ids):
    """Spoken text only (for the reviewer's reconstruction step, before looking at the source)."""
    doc, _, _, _ = load(P)
    B = {b['id']: b for b in doc['blocks']}
    for bid in ids:
        p = authored_plan(P, bid)
        print('=' * 100); print(f'NARRATION {bid} ({B[bid]["type"]})')
        for i, s in enumerate(p['segments']):
            print(f'  [{i}] {s["text"]}')


def plan_view(P, ids):
    """Coverage, segments and their targets (after the reconstruction step)."""
    doc, _, _, _ = load(P)
    B = {b['id']: b for b in doc['blocks']}
    for bid in ids:
        p = authored_plan(P, bid)
        print('=' * 100); print(f'PLAN {bid} ({B[bid]["type"]})'); print('coverage:', p['coverage']); print('context:', p.get('context'))
        rows = table_cells(B[bid]['source']) if B[bid]['type'] == 'table' else None
        for i, s in enumerate(p['segments']):
            print(f'  [{i}] {s["text"]}')
            for t in s['targets']:
                if 'row' in t:
                    print(f'        -> r{t["row"]}c{t["col"]}: {rows[t["row"]][t["col"]][:120]}')
                else:
                    print('        ->', json.dumps(t, ensure_ascii=False)[:200])


OVERLAY = r"""
import sys, json
from PIL import Image, ImageDraw
src, out, rects = sys.argv[1], sys.argv[2], json.loads(sys.argv[3])
im = Image.open(src).convert('RGB'); W, H = im.size; d = ImageDraw.Draw(im)
cols = [(220,0,0),(0,140,0),(0,70,220),(200,0,200),(230,130,0),(0,170,170)]
for k, (seg, label, (x, y, w, h)) in enumerate(rects):
    c = cols[k % len(cols)]
    d.rectangle((round(x*W), round(y*H), round((x+w)*W), round((y+h)*H)), outline=c, width=3)
    d.text((round(x*W)+4, round(y*H)+3), f'[{seg}]', fill=c)
im.save(out); print('overlay', W, H, len(rects), out)
"""


def overlay(P, bid, out):
    doc, _, _, figs = load(P)
    b = next(b for b in doc['blocks'] if b['id'] == bid)
    p = authored_plan(P, bid)
    rects = []; seen = set()
    for i, s in enumerate(p['segments']):
        for t in s['targets']:
            key = tuple(t['rect'])
            if key not in seen:
                seen.add(key); rects.append([i, t['label'], t['rect']])
    pil(OVERLAY, image_file(b, figs), out, json.dumps(rects))


def changed(P, part):
    """Segments changed since the reviewed snapshot (plans_<folder>.reviewed.json), for the blocks of one part."""
    old = {p['blockId']: p for p in json.loads((SP / f'plans_{FOLDER[P]}.reviewed.json').read_text())['plans']}
    ids = [x for x in (HERE / 'parts' / f'{part}.txt').read_text().split() if x]
    for bid in ids:
        new = authored_plan(P, bid); o = old.get(bid)
        ot = [(s['text'].strip(), json.dumps(s['targets'], sort_keys=True)) for s in (o['segments'] if o else [])]
        nt = [(s['text'].strip(), json.dumps(s['targets'], sort_keys=True)) for s in new['segments']]
        if ot == nt and (o or {}).get('coverage') == new['coverage']:
            continue
        print('=' * 100); print(f'CHANGED {bid}: {len(ot)} -> {len(nt)} segments')
        if (o or {}).get('coverage') != new['coverage']:
            print('  coverage now:', new['coverage'])
        oldset = set(ot)
        for i, (t, tg) in enumerate(nt):
            if (t, tg) not in oldset:
                print(f'  NEW [{i}] {t}'); print(f'        targets {tg[:300]}')
        newset = set(nt)
        for i, (t, tg) in enumerate(ot):
            if (t, tg) not in newset:
                print(f'  OLD [{i}] {t}')


if __name__ == '__main__':
    a = sys.argv[1:]
    if a[0] == 'select':
        select()
    elif a[0] == 'list':
        print(json.dumps(selection(a[1]), indent=1))
    elif a[0] == 'brief':
        brief(a[1], a[2:])
    elif a[0] == 'grid':
        grid(a[1], a[2], a[3])
    elif a[0] == 'crop':
        crop(a[1], a[2], *map(float, a[3:7]), a[7])
    elif a[0] == 'check':
        sys.exit(1 if check(a[1], a[2]) else 0)
    elif a[0] == 'narration':
        narration(a[1], a[2:])
    elif a[0] == 'plan':
        plan_view(a[1], a[2:])
    elif a[0] == 'overlay':
        overlay(a[1], a[2], a[3])
    elif a[0] == 'changed':
        changed(a[1], a[2])
    elif a[0] == 'assemble':
        assemble(a[1])
