#!/usr/bin/env python3
"""Export a live reader (GET /api/document, read only) to one markdown file per level-1 chapter.
usage: export_reader_md.py PORT OUTDIR [FIGDIR]   (image paths are made absolute against FIGDIR's parent)"""
import json, sys, re, html, os, urllib.request
port, out = sys.argv[1], sys.argv[2]
figbase = sys.argv[3] if len(sys.argv) > 3 else ''
doc = json.loads(urllib.request.urlopen(f'http://127.0.0.1:{port}/api/document', timeout=30).read())['document']
def text(s):
    s = re.sub(r'</p>\s*<p>', '\n\n', s or '')
    s = re.sub(r'<strong>(.*?)</strong>', r'**\1**', s, flags=re.S)
    s = re.sub(r'<em>(.*?)</em>', r'*\1*', s, flags=re.S)
    s = re.sub(r'<br\s*/?>', '\n', s)
    s = re.sub(r'<(?!/?t[rdh]|/?table)[^>]+>', '', s)
    return html.unescape(s).strip()
os.makedirs(out, exist_ok=True)
chap, lines, n = 'front', [], 0
def flush():
    if lines:
        open(os.path.join(out, f'{n:02d}_{chap}.md'), 'w').write('\n\n'.join(lines) + '\n')
for b in doc['blocks']:
    t = b['type']; lv = int(b.get('level', 0) or 0)
    if t == 'heading' and lv == 1 and lines and b.get('sourceLabel') != 'title':
        flush(); n += 1; lines = []
        chap = re.sub(r'[^a-z0-9]+', '_', text(b['source']).lower())[:40].strip('_') or 'chapter'
    if t == 'heading':
        lines.append('#' * lv + ' ' + text(b['source']))
    elif t == 'paragraph':
        lines.append(text(b['source']))
    elif t == 'equation':
        lines.append('$$\n' + b['source'] + '\n$$')
    elif t == 'callout':
        lines.append('> ' + text(b['source']).replace('\n', '\n> '))
    elif t == 'image':
        src = b['image']['src'] if isinstance(b.get('image'), dict) else b['source']
        lines.append(f'![{text(b.get("caption", ""))}]({os.path.join(figbase, src) if figbase else src})')
    elif t == 'table':
        lines.append(text(b['source']))
flush()
print('exported', n + 1, 'files to', out)
