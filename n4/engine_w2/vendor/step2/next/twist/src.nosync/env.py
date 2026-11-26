import os, sys
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', '..'))   # vendor/ (contains step2/)
QA = os.path.join(ROOT, 'step2/composite_qsk/qsk/engine_a/src.nosync')
for p in (QA, os.path.join(ROOT, 'step2/twoletter/engine_a/src.nosync'), os.path.join(ROOT, 'step2/composite_qsk/composite/engine_a/src.nosync')):
    if p not in sys.path:
        sys.path.insert(0, p)
