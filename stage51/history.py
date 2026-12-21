"""Replay Stages 1-23 without importing any saved table or pickle.

python3 history.py [--list] [--keep NEW_DIRECTORY] [stage numbers ...]
Stage dependencies are rebuilt too. Source files are copied, never symlinked.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
COMMANDS = {
    1: "check_a check_bc controls",
    2: "check_ops check_wz_loop",
    3: "check_push check_wz_chain",
    4: "check_sym",
    5: "check_def",
    6: "check_letters matter konishi integrate",
    7: "check_aux check_n4",
    8: "check_homotopy check_paths",
    9: "check_S",
    10: "dictionary wheel tables anomaly_check",
    11: "konishi_direct integrate_direct check_class anomaly_species",
    12: ["entries class", "entries raw", "entries deriv", "compare"],
    13: "check_gauge_piece check_parametrix",
    14: "check_bracket_form",
    15: ["bootstrap_Q2", "check_Qn 4", "check_Qn_more", "check_nilpotency",
         "kernel_h", "linear_map", "moments_Q2", "tables_Qn"],
    16: ["compare_fan_kernel", "fan_measure", "fan_wick 1", "fan_wick 2", "fan_wick 3",
         "fan_wick_n3 0", "fan_wick_n3 1", "fan_wick_n4", "kite_wick",
         "phys_deriv_direct 3", "physical_Q", "physical_tables"],
    17: ["acyclic_loops", "connection", "fan_original 1", "fan_original 2",
         "fan_original 3 c,b,b,b b,b,b,b g,be,b,b", "fan_original_coeff",
         "fan_original_letters 1", *[f"fan_original_letters 2 {i} 3" for i in range(3)],
         "kite_original", "split_gauge", "standard_gauge"],
    18: "contact_types b_count bubble_all_legs contact_cases counterterm_graphs "
        "dead_legs kend_configurations obstruction_components pairing_checks symplectic_check "
        "triangle_all_legs two_free_legs",
    19: "gauge_path_classes",
    20: "chiral_superpotential diagrams_psi_DDphib konishi_amplitudes konishi_engine_noderiv "
        "w_balance w_exact w_graph_check wheels_with_W",
    21: ["facts3", "graphs3", "graphs3 d2 d1d1", "w_loops3", "w_loops3_control"],
    22: ["check_split_wick", "colour-bubble-check", "homotopy-bridge-manuscript",
         *[f"homotopy-bridge-check --flavours {i}" for i in (1, 3)],
         *[f"check_symbolic_vertices --flavours {i}" for i in (1, 3)]],
    23: ["manuscript_cubic", "manuscript_cubic --colour-bubbles", "manuscript_konishi",
         "check_ward_algebra", "standard_gauge_q1_path",
         *[f"manuscript_cubic --connection {kind} --antichiral-yukawa pre-fix "
           "--no-bubbles --expect-matter-cme-residual" for kind in ("literal", "covariant")]],
}
TARGETS = {
    "entries class": "entries_class", "entries raw": "entries_raw", "entries deriv": "entries_deriv",
    "check_Qn 4": "check_Qn",
    **{f"fan_wick {i}": f"fan_wick_n{i}" for i in (1, 2, 3)},
    **{f"fan_wick_n3 {i}": f"fan_wick_n3_config{i}" for i in (0, 1)},
    "phys_deriv_direct 3": "phys_deriv_direct_order3",
    "fan_original 1": "fan_original_n1", "fan_original 2": "fan_original_n2",
    "fan_original 3 c,b,b,b b,b,b,b g,be,b,b": "fan_original_n3",
    "fan_original_letters 1": "fan_original_letters_n1_part0",
    **{f"fan_original_letters 2 {i} 3": f"fan_original_letters_n2_part{i}" for i in range(3)},
    "graphs3 d2 d1d1": "graphs3_more",
    **{f"homotopy-bridge-check --flavours {i}": f"homotopy-bridge-{i}" for i in (1, 3)},
    **{f"check_symbolic_vertices --flavours {i}": f"symbolic_vertices_{i}" for i in (1, 3)},
    "manuscript_cubic": "manuscript_cubic_source",
    "manuscript_cubic --colour-bubbles": "manuscript_cubic_source_colour",
    "check_ward_algebra": "ward_algebra",
    **{f"manuscript_cubic --connection {kind} --antichiral-yukawa pre-fix "
       "--no-bubbles --expect-matter-cme-residual": f"manuscript_cubic_{kind}_pre_fix"
       for kind in ("literal", "covariant")},
}


def cases(i):
    raw = COMMANDS[i]
    for cmd in (raw.split() if isinstance(raw, str) else raw):
        base, *args = cmd.split()
        name = TARGETS.get(cmd, base)
        target = name + (".log" if i == 6 and base in ("matter", "konishi") else ".json")
        env = {"OUTNAME": target} if name == "graphs3_more" else {}
        yield [base + ".py", *args], target, env


def normalized(file):
    if file.suffix == ".log":
        return re.sub(r"  \([0-9]+s\)$", "", file.read_text().rstrip(), flags=re.M)

    def strip(x):
        if isinstance(x, dict):
            return {k: strip(v) for k, v in x.items() if k not in ("seconds", "time (s)", "elapsed seconds (not used in any check)")}
        if isinstance(x, list):
            rows = [strip(v) for v in x]
            if rows and all(isinstance(v, dict) and set(v)=={"fields","coefficient"} for v in rows):
                # A sparse polynomial is a sum. Preserve its monomials, the order of
                # fields WITHIN each monomial, multiplicities and exact coefficient strings.
                return sorted(rows,key=encode)
            if rows and all(isinstance(v, list) and len(v)==2 and isinstance(v[1],str)
                            and v[1].startswith(r"\operatorname{tr}(") for v in rows):
                return sorted(rows,key=encode)
            return rows
        return x
    return strip(json.loads(file.read_text()))


def encode(x):
    return json.dumps(x, sort_keys=True, ensure_ascii=False).encode()


def difference(a, b, path=()):
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(a.keys() | b.keys()):
            if k not in a or k not in b:
                return (*path, k), "missing in expected" if k not in a else "missing in result"
            if encode(a[k]) != encode(b[k]):
                return difference(a[k], b[k], (*path, k))
    if isinstance(a, list) and isinstance(b, list) and len(a) == len(b):
        for i, (x, y) in enumerate(zip(a, b)):
            if encode(x) != encode(y):
                return difference(x, y, (*path, i))
    return path, (str(a)[:180], str(b)[:180])


def compare(expected, actual):
    a, b = normalized(expected), normalized(actual)
    if encode(a) != encode(b):
        raise ValueError(difference(a, b))
    return hashlib.sha256(encode(b)).hexdigest()


def run(folder, stages, listing=False):
    failed = []
    if not listing:
        for n in [*COMMANDS, 51]:
            (folder / f"stage{n}").mkdir()
            for file in (ROOT / f"stage{n}").glob("*.py"):
                shutil.copyfile(file, folder / f"stage{n}" / file.name)
    for i in stages:
        stage = f"stage{i}"
        records = list(cases(i))
        names = [name for _, name, _ in records]
        assert len(names) == len(set(names))
        assert set(names) >= {f.name for f in (ROOT / stage).glob("*.json")}
        for cmd, target, extra in records:
            key = f"{stage}/{target}"
            if listing:
                opts = "".join(f"{k}={v} " for k, v in extra.items())
                redir = " > " + target if target.endswith(".log") or target == "ward_algebra.json" else ""
                print(f"(cd {stage} && {opts}python3 {' '.join(cmd)}{redir})  # {target}")
                continue
            wd = folder / stage
            log = wd / (Path(target).stem + ".log")
            env = dict(os.environ, PYTHONHASHSEED="0", PYTHONDONTWRITEBYTECODE="1",
                       OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1",
                       TWIST_WORKERS="2", **extra)
            for k in ["PYTHONPATH", "PYTHONOPTIMIZE"]:
                env.pop(k, None)
            if not extra:
                env.pop("OUTNAME", None)
            try:
                with log.open("w") as out:
                    subprocess.run([sys.executable, "-u", *cmd], stdout=out, stderr=subprocess.STDOUT,
                                   cwd=wd, env=env, check=True)
                if target == "ward_algebra.json":
                    shutil.copyfile(log, folder / key)
                digest = compare(ROOT / key, folder / key)
                print(key, digest, flush=True)
            except Exception as exc:
                print(key, "FAIL", exc, log.read_text()[-600:], file=sys.stderr, flush=True)
                failed.append(key)
    if failed:
        sys.exit("Failed: " + " ".join(failed))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--list", action="store_true")
    parser.add_argument("--keep", type=Path, help="keep scratch results in this new directory")
    parser.add_argument("stages", nargs="*", type=int)
    args = parser.parse_args()
    stages = set(args.stages or COMMANDS)
    if not stages <= COMMANDS.keys():
        parser.error("stage numbers must be in 1..23")
    if stages & {12, 14}:
        stages.add(10)
    if args.list:
        run(None, sorted(stages), True)
    elif args.keep:
        args.keep.mkdir()
        run(args.keep.resolve(), sorted(stages))
    else:
        with TemporaryDirectory() as name:
            run(Path(name), sorted(stages))


if __name__ == "__main__":
    main()
