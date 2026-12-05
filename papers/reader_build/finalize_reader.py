#!/usr/bin/env python3
"""Build one final companion-paper reader into ~/Documents/Codex/Reader Files/<slug>.

usage: finalize_reader.py I|II|III
Steps (one heavy process at a time): assemble reviewed plans -> build_reader.py (sentence split, plans validated
against the split document) -> check the split document equals the scratch document the plans were authored on ->
colour-free formula readings -> qa/narration-dispositions.json -> sync_to_cloud.py -> validate_reader.py.
"""
import hashlib, json, os, shutil, subprocess, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
PY = '/Users/libotao/Library/Application Support/AcademicAudio/EnglishGuidePython/bin/python'
NODE_DIR = '/Users/libotao/.cache/codex-runtimes/codex-primary-runtime/dependencies/node'
SKILL = Path.home() / '.codex/skills/academic-audio-lecture/scripts'
SP = Path(os.environ.get('READER_WORK', str(Path(__file__).resolve().parent / 'work')))
FOLDER = {'I': 'I_dr', 'II': 'II_costello', 'III': 'III_twist'}
SLUG = {'I': 'twist-paper-i-dr-reader', 'II': 'twist-paper-ii-costello-reader', 'III': 'twist-paper-iii-twist-reader'}
DEST = Path('/Users/libotao/Documents/Codex/Reader Files')
ENV = dict(os.environ, PATH=NODE_DIR + '/bin:' + os.environ['PATH'])


def run(*cmd):
    print('$', ' '.join(map(str, cmd)), flush=True)
    r = subprocess.run(['/usr/bin/time', '-l', *map(str, cmd)], env=ENV, capture_output=True, text=True)
    rss = next((int(l.split()[0]) for l in r.stderr.splitlines() if 'maximum resident set size' in l), 0)
    print(r.stdout[-3000:]); print(f'   rc={r.returncode} maxRSS={rss/2**20:.0f} MB', flush=True)
    if r.returncode:
        print(r.stderr[-3000:]); sys.exit(r.returncode)
    return r.stdout


P = sys.argv[1]; f = FOLDER[P]; out = DEST / SLUG[P]
assert not out.exists(), f'{out} exists'
run(PY, HERE / 'narration/plantool.py', 'assemble', P)
run(PY, SKILL / 'build_reader.py', '--document', SP / f / 'document.json', '--output', out, '--runtime', SP / 'runtime.json',
    '--figures', SP / f / 'figures', '--source', SP / f / 'source-snapshot.tex', '--plans', SP / f'plans_{f}.json')
final = json.loads((out / 'notion-reader/data/document.json').read_text())['document']
scratch = json.loads((SP / f'build_{f}/notion-reader/data/document.json').read_text())['document']
assert final == scratch, 'final split document differs from the scratch document the plans were authored on'
print('split document identical to the authoring document:', len(final['blocks']), 'blocks')
run(PY, HERE / 'narration/colour_readings.py', out)
shutil.copy2(SP / f'dispositions_{f}.json', out / 'qa/narration-dispositions.json')
cid = hashlib.sha256(str((out / 'notion-reader').resolve()).encode()).hexdigest()[:16]
(out / 'sync_to_cloud.py').write_text((HERE / 'sync_to_cloud_template.py').read_text().replace('__IDENTITY__', cid))
(out / 'sync_to_cloud.py').chmod(0o755)
print('catalog id', cid)
run(PY, SKILL / 'validate_reader.py', out, '--report', out / 'qa/validation-report.json')
