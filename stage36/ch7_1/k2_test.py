"""Recreate the two segment checks of (k2) with the wrong-sign controls."""
import json
from pathlib import Path
from oneloop_u1 import check_k2

if __name__ == "__main__":
    result = {}
    for name in ("t", "tp"):
        result[name] = check_k2(name)
        assert result[name]["(-1)^|a|"] == {"bad pairs": 0, "c values": ["-1"]}
        print(name,result[name],flush=True)
    (Path(__file__).parent / "out" / "k2_test.json").write_text(
        json.dumps(result, indent=1) + "\n"
    )
