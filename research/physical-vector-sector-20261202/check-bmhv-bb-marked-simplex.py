#!/usr/bin/env python3
"""Check complete exact polynomial agreement, rather than a momentum sample."""
from collections import Counter
import hashlib
import json
from pathlib import Path
import sys

reference=Path(sys.argv[1]).read_bytes()
stored=json.loads(reference)
blob=hashlib.sha1(f"blob {len(reference)}\0".encode()+reference).hexdigest()
assert blob=="8dd94462a835d4e06a483058c1ad3eb2dd62e9b8",blob
all_results=[]
for i,arg in enumerate(sys.argv[2:]):
    channel="g2_LV" if i<2 else "g3_LVV"
    a=json.loads(Path(arg).read_text())
    assert set(a)=={channel,channel+"_D0"}
    assert a[channel]==stored[channel],channel
    assert not a[channel+"_D0"]
    counts=Counter(name.split(" :: ")[0] for name in a[channel])
    digest=hashlib.sha256(json.dumps(a,sort_keys=True,separators=(",",":")).encode()).hexdigest()
    all_results.append(dict(channel=channel,records=len(a[channel]),colour_polynomials=sum(map(len,a[channel].values())),double_insertion_nonzero=0,ordered_sequence_counts=dict(sorted(counts.items())),canonical_sha256=digest))
assert len(all_results)==3
assert all_results[0]==all_results[1]
print(json.dumps({"reference_git_blob":blob,"parameter_integrations":all_results},indent=2))
