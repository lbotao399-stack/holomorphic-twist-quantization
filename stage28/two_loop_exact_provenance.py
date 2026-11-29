#!/usr/bin/env python3
"""Complete scientific-source hashes for optional exact graph checkpoints."""
import hashlib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DEPENDENCIES = (
    'stage25/bmhv.py','stage25/conventions.py',
    'stage26/twoloop/eng2.py','stage26/twoloop/series.py',
    'stage26/dr_g3_engine.py','stage26/dr_g3_f_vertices.py','stage26/dr_g3_tensors.py',
    'stage28/exact_fp_engine.py','stage28/two_loop_exact_denominator.py',
    'stage28/two_loop_exact_engine.py','stage28/two_loop_exact_run.py',
    'stage28/two_loop_exact_canonical_review.py','stage28/two_loop_exact_orbits.py',
    'stage28/two_loop_exact_provenance.py',
)


def scientific_source_hashes():
    return {name:hashlib.sha256((ROOT/name).read_bytes()).hexdigest() for name in DEPENDENCIES}
