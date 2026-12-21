"""Regenerate the component graphs of Stage 24 in a private source-only tree."""
import argparse
from itertools import product
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from history import ROOT, compare


def commands():
    for task in ("dens", "q1", "q2fan1", "q2fan", "n5"):
        yield ["../stage51/batch24.py", task], "out/" + ("fan_wick_n5" if task == "n5" else task) + "_*.json"
    yield ["fan_paths.py", "1", "g,be"], "out/fanpaths_n1_g_be.json"
    for word in ("b,b,b", "b,b,g", "b,be,be", "be,be,be", "c,b,b", "c,c,b", "g,be,b", "g,g,b"):
        path = "out/fanpaths_n2_" + word.replace(",", "_")
        yield ["fan_paths.py", "2", word], path + ".json"
        if word in ("b,b,b", "g,be,b"):
            yield ["fan_paths.py", "2", word, "fquad=2"], path + "_fquad2.json"
    for name in ("q1_density_analyze", "q1_tables", "q1_formula", "s2_q0_letters", "s2_calibrate",
                 "s2_compute", "q2_fan_analyze", "fan_paths_analyze", "qn_closed",
                 "feynman_paths", "fpp_bubble", "redef_freedom", "split_facts"):
        stem = {"s2_compute": "s2_results", "s2_calibrate": "s2_calibration"}.get(name, name.removesuffix("_analyze"))
        yield [name+".py"], stem + ".json"
    for cfg, key in product("AB", ("G0", "GS")):
        yield ["covd_check.py", cfg, key], f"covd_check_{cfg}_{key}.json"
    yield ["covd_check.py", "A", "GS", "control"], "covd_control_A_GS.json"


def sources(dest, upto):
    for n in [*range(1, upto + 1), 51]:
        src = ROOT / f"stage{n}"
        for file in src.rglob("*.py"):
            copy = dest / file.relative_to(ROOT)
            copy.parent.mkdir(exist_ok=True, parents=True)
            shutil.copyfile(file, copy)
    shutil.copyfile(ROOT / "stage51/n5.txt", dest / "stage51/n5.txt")


def audit(dest, directory, pattern):
    wanted = sorted(p.relative_to(ROOT) for p in (ROOT / directory).glob(pattern))
    files = sorted(p.relative_to(dest) for p in (dest / directory).glob(pattern))
    assert wanted and files == wanted, (set(wanted) - set(files), set(files) - set(wanted))
    failures = []
    for name in files:
        try:
            print(name, compare(ROOT / name, dest / name), flush=True)
        except ValueError as exc:
            print("FAIL", name, exc, file=sys.stderr, flush=True)
            failures.append(name)
    return failures


def task(dest, directory, cmd):
    env = dict(os.environ, PYTHONHASHSEED="0", PYTHONDONTWRITEBYTECODE="1",
               OPENBLAS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1", OMP_NUM_THREADS="1")
    for key in ("PYTHONPATH", "PYTHONOPTIMIZE"):
        env.pop(key, None)
    wd = dest / directory
    log = wd / ("_".join(Path(k).name for k in cmd) + ".log")
    with log.open("w") as out:
        completed = subprocess.run([sys.executable, "-u", *cmd], cwd=wd, env=env, stdout=out, stderr=subprocess.STDOUT)
    if completed.returncode:
        raise RuntimeError((cmd, completed.returncode, log.read_text()[-1200:]))


def run(dest, verify):
    if not verify:
        sources(dest, 25)
        (dest / "stage24/out").mkdir()
    checked = set()
    failed = []
    for cmd, pattern in commands():
        if not verify:
            task(dest, "stage24", cmd)
        failed.extend(audit(dest, "stage24", pattern))
        checked.update((ROOT / "stage24").glob(pattern))
    assert checked == set((ROOT / "stage24").rglob("*.json"))
    for cmd,pattern in ((["run_s1.py","--xi2"],"out/s1_*.json"),(["run_ct.py"],"out/ct_*.json"),
                        (["letter_check.py"], "letter_check.json"),(["summary.py"],"results.json")):
        if not verify:
            task(dest,"stage25",cmd)
        failed.extend(audit(dest,"stage25",pattern))
        checked.update((ROOT / "stage25").glob(pattern))
    assert checked == set((ROOT / "stage24").rglob("*.json")) | set((ROOT / "stage25").rglob("*.json"))
    if failed:
        sys.exit(f"{len(failed)} output differences")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    opts = parser.add_mutually_exclusive_group()
    opts.add_argument("--keep", type=Path)
    opts.add_argument("--audit-only", type=Path)
    opts.add_argument("--list", action="store_true")
    args = parser.parse_args()
    if args.list:
        for cmd, pattern in commands():
            print("python3", *cmd, "#", pattern)
    elif args.audit_only:
        run(args.audit_only.resolve(), True)
    elif args.keep:
        args.keep.mkdir()
        run(args.keep.resolve(), False)
    else:
        with TemporaryDirectory() as name:
            run(Path(name), False)
