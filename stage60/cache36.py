"""Generate every degree at most two entry of the two archived heat tables."""

from itertools import product
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "stage36/ch6_0_3"))
import c135_integrals as heat  # noqa: E402

if __name__ == "__main__":
    heat.CACHE = ROOT / "stage36/ch7_1/out/integral_cache_c135.json"
    heat._TABLE = {}
    for prefix in ("fin", "div1_", "div2_"):
        for i in (1, 2, 3):
            for alpha in product(range(3), repeat=4):
                if sum(alpha) <= 2:
                    heat.table_entry(alpha, prefix + str(i))
    assert len(heat._TABLE) == 135
    print("generated", len(heat._TABLE), "heat coefficients")
    heat.save()
