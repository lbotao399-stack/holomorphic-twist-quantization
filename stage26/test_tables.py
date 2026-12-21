"""Regenerate the historical split by external fields and derivative order."""

import json
from pathlib import Path
import dcompare
import density


def main():
    gauge = {
        (x, y) for x, y, *_ in dcompare.ROWS if x != "c" and y != "c" and "f" in (x, y)
    }
    ghost = {(x, y) for x, y, *_ in dcompare.ROWS} - gauge
    for path, subset, n in [
        ("density.json", gauge, 0),
        ("dcompare_gauge_N4.json", gauge, 4),
        ("dcompare_ghost_N6.json", ghost, 6),
    ]:
        rows = dcompare.main(n, only=subset) if n else density.main(only=subset)
        assert set(rows) == {x + " " + y for x, y in subset}
        assert all(row["equal"] for row in rows.values())
        if n:
            # The archived comparison contains just the two-site projection.
            for row in rows.values():
                row.pop("one_site")
        Path(__file__).with_name(path).write_text(json.dumps(rows, indent=1))


if __name__ == "__main__":
    main()
