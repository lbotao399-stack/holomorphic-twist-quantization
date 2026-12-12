#!/usr/bin/env python3
"""Compare independently reintegrated g^4 primitive labels and coefficients."""
from collections import Counter
import hashlib
import json
from pathlib import Path
import sys
ref=Path(sys.argv[1]).read_bytes()
pin=hashlib.sha1(f"blob {len(ref)}\0".encode()+ref).hexdigest()
assert pin=="ef0d1b49eb436adc8143c488539bbcf66d309397",pin
a=json.loads(ref)
b=json.loads(Path(sys.argv[2]).read_bytes())
assert set(a)==set(b)=={"g4_LVVV","g4_LVVV_D0"}
assert b==a
assert not b["g4_LVVV_D0"]
r=b["g4_LVVV"]
print(json.dumps({
    "reference_git_blob":pin,"diagram_records":len(r),
    "colour_polynomials":sum(map(len,r.values())),
    "ordinary_pole_records":sum(any(t["pole"]!="0" for t in xs.values()) for xs in r.values()),
    "bulk_defect_records":len(b["g4_LVVV_D0"]),
    "ordered_bulk_sequences":dict(sorted(Counter(k.split(" :: ")[0] for k in r).items())),
    "canonical_sha256":hashlib.sha256(json.dumps(b,sort_keys=True,separators=(",",":")).encode()).hexdigest(),
},indent=2))
