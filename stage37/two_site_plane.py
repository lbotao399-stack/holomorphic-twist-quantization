"""Compare the two-loop Wick polynomials before integrating the proper times."""
import argparse
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def read(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def compare(zero, first, second):
    counts = {}
    planes = []
    zeros = []
    for segment, folder in enumerate((first, second), 1):
        placements = moments = terms = 0
        for index in range(len(json.loads((HERE / "two_site_incidence.json").read_text()))):
            suffix = f"{segment}_{index:03}.json.gz"
            original = read(zero / ("site_" + suffix))
            plane = read(folder / ("plane_" + suffix))
            for name in ("graph", "route", "chords", "placements_and_inputs"):
                assert original[name] == plane[name], (index, name)
            reference = {tuple(row[:-1]): row[-1] for row in original["moments"]}
            assert len(reference) == len(plane["moments"])
            for row in plane["moments"]:
                entries = []
                for a, b, c, k1, k2, l1, l2, polynomial in row[-1]:
                    assert (k1, k2, l1, l2) == (0, 0, 0, 0)
                    assert "c0" not in polynomial   # First external momentum scale.
                    entries.append([a, b, c, polynomial])
                assert entries == reference.pop(tuple(row[:-1])), (index, row[:-1])
                terms += len(entries)
            assert not reference
            placements += plane["placements_and_inputs"]
            moments += len(plane["moments"])
            planes.append(plane)
            zeros.append(original)
        counts[segment] = dict(placements=placements, nonzero=moments, covariance_terms=terms)
    for name, records in (("plane", planes), ("zero", zeros)):
        with gzip.GzipFile(str(HERE / "data" / f"two_site_{name}_wick.jsonl.gz"), "wb", mtime=0) as out:
            for row in records:
                out.write((json.dumps(row, separators=(",", ":")) + "\n").encode())
    (HERE / "two_site_plane.json").write_text(json.dumps(counts, indent=2) + "\n")
    print(counts)


def collect_general(folder):
    """Collect the four-component holomorphic calculation in the atlas order."""
    manifest=json.loads((HERE/"two_site_incidence.json").read_text())
    graph_ids={json.dumps(graph,sort_keys=True):i for i,graph in enumerate(manifest)}
    assert len(graph_ids)==len(manifest)
    records={}
    with gzip.open(HERE/"data/two_site_zero_wick.jsonl.gz","rt") as stream:
        reference={(r["segment"],r["index"]):r for r in map(json.loads,stream)}
    for source in folder.glob("general_*.json.gz"):
        row=read(source)
        row["index"]=graph_ids[json.dumps(row["graph"],sort_keys=True)]
        key=row["segment"],row["index"]
        zero=reference[key]
        assert key not in records
        assert all(row[k]==zero[k] for k in ("graph","chords","route","placements_and_inputs"))
        expected={tuple(r[:-1]):r[-1] for r in zero["moments"]}
        for *placement,terms in row["moments"]:
            reduced=[]
            for a,b,c,k1,k2,l1,l2,coefficient in terms:
                assert not any((k1,k2,l1,l2))
                assert not any(v in coefficient for v in ("c0","c1","c2","c3"))
                reduced.append([a,b,c,coefficient])
            assert reduced==expected.pop(tuple(placement))
        assert not expected
        row["moments"].sort(key=lambda r:r[:-1])
        records[key]=row
    assert records.keys()==reference.keys()
    with gzip.GzipFile(str(HERE/"data/two_site_general_plane.jsonl.gz"),"wb",mtime=0) as out:
        for key in sorted(records):
            out.write((json.dumps(records[key],separators=(",",":"))+"\n").encode())
    print(len(records),"graph and segment assignments with four independent external components")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("directories",type=Path,nargs="+")
    parser.add_argument("--general",action="store_true",help="collect general-plane runs from one directory")
    args = parser.parse_args()
    if args.general and len(args.directories)==1:
        collect_general(args.directories[0])
    elif not args.general and len(args.directories)==3:
        compare(*args.directories)
    else:
        parser.error("use --general with one directory, or supply the zero, first and second directories")
