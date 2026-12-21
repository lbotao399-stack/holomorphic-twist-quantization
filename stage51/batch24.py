"""Single-process Stage 24 reruns. The working directory must be a fresh Stage 24."""
from functools import cache
from itertools import product, combinations_with_replacement
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
WD = ROOT / "stage24"
OUT = WD / "out"
LETTERS = ("c", "b", "g", "be")


def one_loop(density):
    import q1_pairs as q1
    import q1_density as dens
    from run_all import patterns
    from q1_transport import analyse
    import fast24
    fast24.install(q1)
    prefix, method = ("dens", dens.run) if density else ("q1", q1.run)
    pairs = product(LETTERS, repeat=2) if density else combinations_with_replacement(LETTERS, 2)
    for x, y in pairs:
        order = 1 if density else (3 if (x, y) == ("g", "be") else 2)
        for dx, dy in patterns(order):
            target = OUT / f"{prefix}_{x}{dx}_{y}{dy}.json"
            record = method(x, y, dx, dy)
            target.write_text(json.dumps(record, indent=1))
            if not density:
                analyse(target)
            print(target.name, record["seconds"], flush=True)


def two_loop(n):
    sys.argv = ["run_q2_fan.py", str(n)]
    from run_q2_fan import job
    import q2_fan as F
    fans = [F.Fan(n,F.CONFIGS[j]) for j in (0,1)]
    for word in product(LETTERS, repeat=n+1):
        print(*job(word,fans=fans), flush=True)


def fifth():
    # The input file contains only words (not their computed values).
    sys.path.insert(0, str(ROOT / "stage16"))
    import fan_wick
    constructor = fan_wick.Fan
    state = {}

    def make(n, a, p, theory):
        assert n == 5 and a == state.setdefault("a", a) and p == state.setdefault("p", p)
        if "fan" not in state:
            state["fan"] = constructor(n, a, p, theory)
        return state["fan"]
    fan_wick.Fan = make
    fan_wick.Theory = cache(fan_wick.Theory)
    for word in (HERE / "n5.txt").read_text().splitlines():
        assert len(word.split(",")) == 6 and set(word.split(",")) <= set(LETTERS)
        sys.argv = ["fan_wick_n5.py", word]
        runpy.run_path(str(WD / "fan_wick_n5.py"), run_name="__main__")


if __name__ == "__main__":
    sys.path.insert(0, str(WD))
    task = sys.argv[1]
    if task in ("dens", "q1"):
        one_loop(task == "dens")
    elif task == "n5":
        fifth()
    else:
        assert task in ("q2fan1", "q2fan")
        two_loop(1 if task == "q2fan1" else 2)
