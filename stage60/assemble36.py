"""Recreate the twelve-row gauge array and the two separate matter objects."""

import argparse
import json
from pathlib import Path
import sys

folder = Path(__file__).resolve().parents[1] / "stage36/ch6_2_4_5"
sys.path.insert(0, str(folder))
from ch62_analysis import analyse  # noqa: E402


def main(theory):
    tags = sorted(
        p.stem.removeprefix("op_G0_")
        for p in (folder / "out").glob(f"op_G0_*_{theory}.json")
    )
    if theory == "gauge":
        expected = [
            f"{x}{i}_{y}{j}_gauge"
            for x, y in (("c", "b"), ("g", "b"), ("g", "be"))
            for i, j in (("1", "2"), ("1", ""), ("", "1"), ("", ""))
        ]
        assert tags == sorted(expected), tags
        rows = [analyse(tag) for tag in tags]
        out = {"ch62_analysis": rows}
    else:
        assert tags == ["g1_be2_matter", "g1_be_matter"], tags
        out = {"ch62_analysis_" + t: analyse(t) for t in tags}
    for name, data in out.items():
        dest = folder / "out" / (name + ".json")
        dest.write_text(json.dumps(data, indent=1, default=str) + "\n")
        print(name, len(data), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("theory", choices=("gauge", "matter"))
    main(parser.parse_args().theory)
