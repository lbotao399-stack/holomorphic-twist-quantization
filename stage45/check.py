"""Replay this stage sequentially. Never rewrite the recorded outputs."""
from difflib import unified_diff
from pathlib import Path
from subprocess import run
import sys

HERE=Path(__file__).resolve().parent
TESTS=HERE

if not __debug__:
    raise SystemExit('Assertions must be enabled')
for name in ('lines','wick','cubic','parallel','seagull','heat'):
    path=TESTS/(name+'.py')
    target=TESTS/(name+'.log')
    expected=target.read_text()
    actual=run([sys.executable,str(path)], cwd=HERE, text=True, stdout=-1, check=True).stdout
    if expected!=actual:
        print(''.join(unified_diff(expected.splitlines(True),actual.splitlines(True),
                                   fromfile=str(target),tofile='new')))
        raise SystemExit(1)
    print(f'{path.name}: {len(expected.splitlines())} recorded lines matched',flush=True)
