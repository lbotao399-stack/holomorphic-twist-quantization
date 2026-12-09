# Three-way splice of a LaTeX revision into a live reader (used 2026-12-08, commit 46db474).
# base = tex2reader output of the previous commit, ours = of the new sources, live = GET /api/document.
# Unedited blocks follow LaTeX; learner-edited blocks are token-merged or kept; paragraphs with a learner
# edit that LaTeX replaced are kept and the new LaTeX version skipped. PUT is revision-guarded; backup in
# <reader>/qa/backups/. SP (scratch dirs rold/ rnew/) and the HOLD_* sets are specific to that round.
#!/usr/bin/env python3
"""Three-way splice of a rebuilt paper into a live reader document.

usage: splice_reader.py I|II|III [--apply]

base   = sentence split of the conversion of the committed LaTeX (what the reader was built from)
theirs = the live reader document (learner edits)
ours   = sentence split of the conversion of the edited LaTeX
A block is taken from `ours` only where the live block still equals the base block (links ignored);
new blocks are inserted after their predecessor in `ours`. Everything else in the live document is kept.
With --apply: back up the live revision, PUT with the revision guard, read the saved revision back.
"""
import copy, json, re, sys, urllib.request
from pathlib import Path

SK = Path.home() / '.codex/skills/academic-audio-lecture/scripts'
sys.path.insert(0, str(SK))
from sentence_blocks import transform_document  # noqa: E402
from build_reader import ConfiguredRenderer  # noqa: E402

SP = Path('/private/tmp/claude-501/s/736038451704/scratchpad')
FOLDER = {'I': 'I_dr', 'II': 'II_costello', 'III': 'III_twist'}
SLUG = {'I': 'twist-paper-i-dr-reader', 'II': 'twist-paper-ii-costello-reader', 'III': 'twist-paper-iii-twist-reader'}
PORT = {'I': 8805, 'II': 8807, 'III': 8806}
RF = Path('/Users/libotao/Documents/Codex/Reader Files')


def norm(b):
    s = json.dumps({k: v for k, v in b.items() if k in ('type', 'source', 'level', 'items', 'rows', 'src', 'caption')},
                   sort_keys=True, ensure_ascii=False)
    return re.sub(r'href=\\"[^"\\]*\\"', 'href=""', s)


def tokens(s):
    return re.findall(r'\s+|[^\s<>]+|<[^>]*>|[<>]', s)


def hunks(a, b):
    import difflib
    sm = difflib.SequenceMatcher(None, a, b, autojunk=False)
    return [(i1, i2, b[j1:j2]) for op, i1, i2, j1, j2 in sm.get_opcodes() if op != 'equal']


def merge3(base, live, ours):
    """Token-level three-way merge; None on a genuine conflict."""
    a, l, o = tokens(base), tokens(live), tokens(ours)
    hl, ho = hunks(a, l), hunks(a, o)
    allh = sorted([(h, 'l') for h in hl] + [(h, 'o') for h in ho], key=lambda x: (x[0][0], x[0][1]))
    out, pos, k = [], 0, 0
    while k < len(allh):
        (i1, i2, rep), who = allh[k]
        group = [allh[k]]; end = i2; k += 1
        while k < len(allh) and (allh[k][0][0] < end or (allh[k][0][0] == i1 and allh[k][0][1] == i1 == end)):
            group.append(allh[k]); end = max(end, allh[k][0][1]); k += 1
        sides = {w for _, w in group}
        if len(sides) == 2:
            gl = [h for h, w in group if w == 'l']; go = [h for h, w in group if w == 'o']
            if gl != go:
                return None
            group = [(h, 'o') for h in go]
        out.extend(a[pos:group[0][0][0]])
        cur = group[0][0][0]
        for (j1, j2, r), _ in group:
            out.extend(a[cur:j1]); out.extend(r); cur = j2
        pos = cur
    out.extend(a[pos:])
    return ''.join(out)


def split(doc, runtime):
    r = ConfiguredRenderer(runtime)
    try:
        out, _ = transform_document(doc, r)
    finally:
        r.close()
    return out


def get(url):
    with urllib.request.urlopen(url) as f:
        return json.load(f)


def main():
    P = sys.argv[1]; apply = '--apply' in sys.argv
    f = FOLDER[P]; root = RF / SLUG[P]
    runtime = json.loads((root / 'qa/runtime.json').read_text())
    base = split(json.loads((SP / f'rold/{f}/document.json').read_text()), runtime)
    ours = split(json.loads((SP / f'rnew/{f}/document.json').read_text()), runtime)
    live = get(f'http://127.0.0.1:{PORT[P]}/api/document')
    rev, theirs = live['revision'], live['document']
    B = {b['id']: b for b in base['blocks']}; O = {b['id']: b for b in ours['blocks']}
    T = {b['id']: b for b in theirs['blocks']}
    report = {'paper': P, 'liveRevision': rev, 'replaced': [], 'removed': [], 'inserted': [], 'conflicts': [],
              'baseMissingFromLive': sum(1 for i in B if i not in T)}
    import difflib
    origin = lambda b: (b.get('sentenceSplit') or {}).get('originId', b['id'])
    protected = set()
    for b in theirs['blocks']:
        i = b['id']
        if i in B and i not in O and norm(b) != norm(B[i]):
            protected.add(origin(B[i]))
    def paras(doc, ids):
        out = {}
        for b in doc['blocks']:
            if b['id'] in ids:
                out.setdefault(origin(b), []).append(re.sub(r'<[^>]+>', '', b.get('source', '')))
        return {k: ' '.join(v) for k, v in out.items()}
    old_paras = paras(base, {i for i in B if i not in O})
    new_paras = paras(ours, {i for i in O if i not in B})
    skip_new = set()
    for r in protected:
        for n, txt in new_paras.items():
            if difflib.SequenceMatcher(None, old_paras.get(r, ''), txt, autojunk=False).ratio() > 0.6:
                skip_new.add(n)
    HOLD_OLD = {'I': {'p1-summaryblock-2f29afe31b', 'p1-summaryblock-957240e48a'}}.get(P, set())
    HOLD_NEW = {'I': {'p1-summaryblock-d75de72018', 'p1-summaryblock-af2ec92e7f'}}.get(P, set())
    protected |= HOLD_OLD; skip_new |= HOLD_NEW
    report['protectedParagraphs'] = sorted(protected); report['skippedNewParagraphs'] = sorted(skip_new)
    blocks = copy.deepcopy(theirs['blocks'])
    idx = {b['id']: k for k, b in enumerate(blocks)}
    # replaced or removed blocks
    keep = []
    for b in blocks:
        i = b['id']
        if i in B and i in O and norm(B[i]) != norm(O[i]):
            if norm(b) == norm(B[i]):
                nb = copy.deepcopy(O[i])
                for k, v in b.items():
                    if k not in nb and k not in ('source',):
                        nb[k] = v
                keep.append(nb); report['replaced'].append(i); continue
            m = merge3(B[i].get('source', ''), b.get('source', ''), O[i].get('source', ''))
            if m is not None and b.get('type') == O[i].get('type') == B[i].get('type'):
                nb = copy.deepcopy(b); nb['source'] = m
                keep.append(nb); report['replaced'].append(i + ' (merged)'); continue
            report['conflicts'].append({'id': i, 'why': 'changed in LaTeX and edited in the reader'})
        elif i in B and i not in O:
            if origin(B[i]) in protected:
                keep.append(b); continue
            if norm(b) == norm(B[i]):
                report['removed'].append(i); continue
            report['conflicts'].append({'id': i, 'why': 'removed from LaTeX but edited in the reader'})
        keep.append(b)
    blocks = keep
    # inserted blocks, in the order of `ours`
    present = {b['id'] for b in blocks}
    prev = None
    for b in ours['blocks']:
        i = b['id']
        if i not in B and i not in present and origin(b) not in skip_new:
            pos = 0
            if prev is not None:
                pos = next(k for k, x in enumerate(blocks) if x['id'] == prev) + 1
            blocks.insert(pos, copy.deepcopy(b)); present.add(i); report['inserted'].append(i)
        if i in present:
            prev = i
    merged = dict(theirs, blocks=blocks)
    report['blocks'] = [len(theirs['blocks']), len(blocks)]
    (SP / f'splice_{P}.json').write_text(json.dumps({'revision': rev, 'document': merged}, ensure_ascii=False))
    (SP / f'splice_{P}_report.json').write_text(json.dumps(report, ensure_ascii=False, indent=1))
    print(json.dumps({k: (len(v) if isinstance(v, list) else v) for k, v in report.items()}))
    if not apply:
        return
    bdir = root / 'qa/backups'; bdir.mkdir(parents=True, exist_ok=True)
    (bdir / f'before-cutforest-rev{rev:06d}.json').write_text(json.dumps(live, ensure_ascii=False))
    import shutil
    figs = SP / f'rnew/{f}/figures'
    for b in report['inserted']:
        pass
    for b in merged['blocks']:
        s = b.get('source', '') if isinstance(b.get('source'), str) else ''
        for m in re.findall(r'figures/([A-Za-z0-9_.-]+\.png)', s):
            dst = root / 'notion-reader/figures' / m
            if not dst.exists() and (figs / m).exists():
                shutil.copy2(figs / m, dst); print('copied figure', m)
    req = urllib.request.Request(f'http://127.0.0.1:{PORT[P]}/api/document', method='PUT',
                                 data=json.dumps({'revision': rev, 'document': merged}).encode(),
                                 headers={'Content-Type': 'application/json'})
    try:
        with urllib.request.urlopen(req) as r:
            new_rev = json.load(r)['revision']
    except urllib.error.HTTPError as e:
        print('PUT failed', e.code, e.read()[:300]); sys.exit(2)
    back = get(f'http://127.0.0.1:{PORT[P]}/api/document')
    ok = back['revision'] == new_rev and [b['id'] for b in back['document']['blocks']] == [b['id'] for b in blocks]
    print('saved revision', new_rev, 'readback', ok)


if __name__ == '__main__':
    main()
