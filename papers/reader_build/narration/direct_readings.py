#!/usr/bin/env python3
"""Compute the reader's automatic direct readings for every inventory candidate (speech-only, no writes to readers).
usage: direct_readings.py SCRATCH_READER_ROOT OUT.json"""
import json, os, subprocess, sys
from pathlib import Path
root = Path(sys.argv[1]); out = Path(sys.argv[2])
NODE_DIR = '/Users/libotao/.cache/codex-runtimes/codex-primary-runtime/dependencies/node'
env = dict(os.environ, PATH=NODE_DIR + '/bin:' + os.environ['PATH'],
           NODE_PATH=NODE_DIR + '/node_modules:' + str(Path.home() / 'Library/Application Support/AcademicAudio/ReaderDependencies/node_modules'))
doc = json.loads((root / 'notion-reader/data/document.json').read_text())['document']
inv = json.loads((root / 'notion-reader/source/narration-review-needed.json').read_text())['items']
B = {b['id']: b for b in doc['blocks']}
reqs = [B[i['blockId']] for i in inv]
p = subprocess.run([NODE_DIR + '/bin/node', str(root / 'notion-reader/authoring/speech_plan.cjs')],
                   input='\n'.join(json.dumps({'block': b, 'language': 'en-US'}) for b in reqs) + '\n',
                   capture_output=True, text=True, env=env, cwd=str(root / 'notion-reader'))
res = {}
for b, line in zip(reqs, p.stdout.splitlines()):
    r = json.loads(line)
    res[b['id']] = {'ok': r['ok'], 'words': len(r.get('speech', '').split()), 'speech': r.get('speech', r.get('error'))}
out.write_text(json.dumps(res, indent=1, ensure_ascii=False))
print(len(res), 'readings;', sum(not r['ok'] for r in res.values()), 'errors', p.stderr[-500:])
