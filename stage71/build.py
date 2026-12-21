"""Check the archived source against its tracked PDF in a clean scratch directory."""

import argparse
from hashlib import sha256
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

import pymupdf

SOURCE = Path(__file__).resolve().parents[1] / "article_current"
GROUPS = {
    22: [
        "thm:physical-existence-full",
        "prop:rigid-ghost-restriction",
        "prop:quartic-vertex-check",
        "thm:transfer",
    ],
    23: ["thm:obs", "thm:physical-shortcut", "prop:konishi"],
    24: ["prop:allentries", "prop:sn-fan"],
    25: ["lem:bmhv-pp", "thm:bmhv-s1", "thm:bmhv-vs-hk", "thm:bmhv-alld"],
}


def build(target):
    for pat in ("*.tex", "fig*.pdf"):
        for old in sorted(SOURCE.glob(pat)):
            shutil.copyfile(old, target / old.name)
    env = dict(os.environ, FORCE_SOURCE_DATE="1", SOURCE_DATE_EPOCH="1796209619")
    for i in range(3):
        res = subprocess.run(
            [
                "pdflatex",
                "-no-shell-escape",
                "-halt-on-error",
                "-interaction=nonstopmode",
                "main.tex",
            ],
            cwd=target,
            env=env,
            capture_output=True,
            encoding="latin1",
        )
        if res.returncode:
            raise RuntimeError(res.stdout[-1500:])
    assert "undefined references" not in res.stdout
    return target / "main.pdf"


def anchors():
    sections = re.findall(r"\\input\{([^{}]+)\}", (SOURCE / "main.tex").read_text())
    files = {s: (SOURCE / (s + ".tex")).read_text().splitlines() for s in sections}
    for stage, labels in GROUPS.items():
        for label in labels:
            tag = r"\label{" + label + "}"
            matches = [
                (s, i)
                for s, lines in files.items()
                for i, line in enumerate(lines, 1)
                if tag in line.split("%", 1)[0]
            ]
            assert len(matches) == 1, (label, matches)
            print(stage, label, *matches[0])


def compare(old, new):
    with pymupdf.open(old) as a, pymupdf.open(new) as b:
        assert len(a) == len(b) == 119
        assert a.xref_length() == b.xref_length() == 3839

        def content(f):
            data = f.read_bytes()
            cut = data.rindex(b"3837 0 obj\n")
            return data[:cut]

        body = content(old)
        assert body == content(new)
        for j in range(1, 3837):
            assert a.xref_object(j) == b.xref_object(j), j
            assert a.xref_stream_raw(j) == b.xref_stream_raw(j), j
        print("pages", len(a), "identical numbered objects", 3836)
        print("identical leading bytes", len(body), "sha256", sha256(body).hexdigest())

        def metadata(doc):
            data = doc.xref_object(3837)
            return re.sub(r"D:20261202(?:030659-08'00'|110659Z)", "same UTC", data)

        assert metadata(a) == metadata(b)

        def trailer(doc, f):
            obj = doc.xref_object(3838)
            assert "/W [ 1 3 1 ]" in obj
            raw = doc.xref_stream(3838)
            assert len(raw) == 5 * 3839
            data = f.read_bytes()
            rows = []
            for k in range(3839):
                row = raw[k * 5 : (k + 1) * 5]
                if row[0] == 1:
                    offset = int.from_bytes(row[1:4], "big")
                    assert data.startswith(f"{k} 0 obj".encode(), offset), (k, offset)
                    row = row[:1] + row[-1:]
                rows.append(row)
            obj = re.sub(r"/ID \[.*?\]|/Length \d+", "", obj)
            return obj, rows

        assert trailer(a, old) == trailer(b, new)
        print(
            "metadata and cross-references agree after date, ID, length and offset checks"
        )
        print("checked 13 labels in the included article_current sections")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--rebuilt", type=Path, help="read a previously rebuilt copy")
    args = p.parse_args()
    anchors()
    with tempfile.TemporaryDirectory() as tmp:
        new = args.rebuilt or build(Path(tmp))
        compare(SOURCE / "main.pdf", new)
