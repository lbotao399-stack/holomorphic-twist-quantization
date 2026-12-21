"""Run historical calculations in a separate directory with a fixed Python seed."""

from pathlib import Path
import argparse
import os
import shutil
import subprocess
import sys

from jobs import JOBS, PLANS

ROOT = Path(__file__).resolve().parents[1]


def prepare(target):
    target.mkdir(parents=True)
    for source in [
        ROOT / "article_current/checks",
        *(ROOT / f"stage{num}" for num in range(1, 61)),
    ]:
        for path in source.rglob("*.py"):
            dest = target / path.relative_to(ROOT)
            dest.parent.mkdir(exist_ok=True, parents=True)
            shutil.copyfile(path, dest)
    # Certified lower-stage tables are references in subsequent comparisons.
    for name in ["stage24", "stage25"]:
        for path in (ROOT / name).rglob("*.json"):
            dest = target / path.relative_to(ROOT)
            dest.parent.mkdir(exist_ok=True, parents=True)
            shutil.copyfile(path, dest)
    for stage in JOBS.values():
        for folder, *_ in stage:
            (target / folder / "out").mkdir(exist_ok=True, parents=True)


def run(target, groups):
    env = dict(
        os.environ,
        PYTHONHASHSEED="0",
        PYTHONDONTWRITEBYTECODE="1",
        OMP_NUM_THREADS="1",
        VECLIB_MAXIMUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
    )
    for key in (
        "PYTHONOPTIMIZE",
        "PYTHONPATH",
        "CR_SU",
        "OPSIG_TAG",
        "OPSIG_CONFIGS",
        "OPSIG_NOCACHE",
        "OPSIG_CLEARV",
        "OPSIG_CCLEAR",
        "GKEY",
    ):
        env.pop(key, None)
    for group in groups:
        env["Q2_SIGNS"] = {"31preC111": "preC111", "31C135": "C135"}.get(
            group.replace("31fit", "31"), "C111"
        )
        for folder, *cmd in JOBS[group]:
            print(folder, *cmd, flush=True, file=sys.stderr)
            current = target / folder
            if cmd[0] == "majrun.py":
                (current / "out" / "chunks").mkdir(exist_ok=True)
            if folder == "stage34/gauge_family" and cmd[0] == "part.py":
                colour = cmd[1]
                dest = current / "out" / "bb_parts"
                dest.mkdir(exist_ok=True)
                part = dict(
                    env,
                    OPSIG_CONFIGS=colour,
                    OPSIG_TAG="_cfg" + colour,
                    OPSIG_CCLEAR="1",
                )
                subprocess.run(
                    [sys.executable, "-u", "op_sigma.py", "b", "-", "b", "-", "matter"],
                    cwd=current,
                    env=part,
                    check=True,
                )
                leaf = "opsig_b_b_matter_cfg" + colour + ".json"
                (current / "out" / leaf).rename(dest / leaf)
                continue
            local = dict(env, OPSIG_CCLEAR="1") if cmd[0] == "op_sigma.py" else env
            if group == "35ct":
                local = dict(env, GKEY="GS")
                (current / "out" / "ct_GS").mkdir(exist_ok=True)
            if cmd[0] == "covd_pairs.py":
                local = dict(env, LX=cmd[-2], LY=cmd[-1])
                cmd = cmd[:-2]
            subprocess.run(
                [sys.executable, "-u", *cmd], cwd=current, env=local, check=True
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("target", type=Path)
    parser.add_argument("groups", nargs="+", choices=sorted({*JOBS, *PLANS}))
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    groups = [g for name in args.groups for g in PLANS.get(name, [name])]
    target = args.target.resolve()
    if ROOT == target or ROOT in target.parents:
        raise SystemExit("Choose a new replay directory outside the source tree")
    prepare(target)
    run(target, groups)
    print(
        "completed",
        sum(len(JOBS[g]) for g in groups),
        "commands",
        *args.groups,
        flush=True,
    )
