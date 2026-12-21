"""Reproduce physical coefficients or run the research checks sequentially.

python3 -B research.py examples
python3 -B research.py check 43 69 70
python3 -B research.py check --all
"""

from pathlib import Path
import argparse
import difflib
import os
import subprocess
import sys

ROOT = Path(__file__).resolve().parent


def command(file, *args, expected=None):
    env = dict(
        os.environ,
        PYTHONHASHSEED="0",
        PYTHONDONTWRITEBYTECODE="1",
        OMP_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        VECLIB_MAXIMUM_THREADS="1",
    )
    for var in ("PYTHONOPTIMIZE", "PYTHONPATH"):
        env.pop(var, None)
    file = ROOT / file
    proc = subprocess.run(
        [sys.executable, "-B", "-u", file.name, *args],
        cwd=file.parent,
        env=env,
        text=True,
        check=True,
        stdout=subprocess.PIPE if expected is not None else None,
    )
    if expected is not None:
        want = (file.parent / expected).read_text()
        if want != proc.stdout:
            print(
                "".join(
                    difflib.unified_diff(
                        want.splitlines(True), proc.stdout.splitlines(True)
                    )
                )
            )
            raise SystemExit(str(file) + " changed")
        print(expected, "verified", flush=True)


def check(number):
    print("Stage", number, flush=True)
    if number == 42:
        command("stage42/split/certificate.py", expected="certificate.log")
        command("stage42/eft/check_period.py", expected="period.log")
        command("stage42/eft/check_charge.py", expected="charge.log")
    elif number in (
        73,
        74,
        75,
        76,
        77,
        78,
        79,
        80,
        81,
        82,
        83,
        84,
        85,
        86,
        87,
        88,
        89,
        90,
        91,
    ):
        command(f"stage{number}/check.py", expected="check.log")
    elif number == 71:
        command("stage71/build.py", expected="build.log")
    else:
        command(f"stage{number}/check.py", *(["--graphs"] if number == 46 else []))
    print("Passed", number, flush=True)


def examples():
    from fractions import Fraction
    from math import factorial

    sys.path.insert(0, str(ROOT / "stage69"))
    from ordinary import Ordinary, sp

    g = sp.Symbol("g")
    T = Ordinary({}, {(0, 0, 0): 1, (0, 1, 1): -1}, {}, g)
    word = (("beta", 0, 0, 0), ("gamma", 0, 0, 0))
    result = T.act(1, word)
    key = (("c", 0, 0, 1), ("c", 0, 1, 0))
    assert set(result) == {key}
    assert sp.simplify(result[key] + sp.I * g**2 / (16 * sp.sqrt(2) * sp.pi**2)) == 0
    print("Charged pair, Stage 69 leading s_1 in physical letters")
    print(word, "->", result)
    sys.path.insert(0, str(ROOT / "stage70"))
    from source import act

    n = 2
    W = {(0,) * (n + 3): Fraction(1, factorial(n + 3))}
    Wbar = {(0, 0): Fraction(1, 2)}
    X = (("gamma", 0, 0, 0),) * n + (("beta", 0, 0, 0),)
    for charge in (False, True):
        raw = act(n, X, W, Wbar, charge=charge)
        ((key, c),) = raw.items()
        assert c == Fraction(-1, 6) and key[-1] == (1, 0, 0, 0, 0, 0, 0)
        value = c * (-sp.I * sp.sqrt(2) if charge else 1) / (16 * sp.pi**2) ** n
        print(
            "Stage 70",
            "physical Q_2" if charge else "composite T_2",
            "coefficient of P^2 at W Wbar =",
            value,
        )


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    sub = p.add_subparsers(dest="task", required=True)
    sub.add_parser("examples", help="two physical BMHV examples")
    c = sub.add_parser("check", help="sequential checks, default 43 69 70")
    available = [
        42,
        *range(43, 60),
        *range(61, 71),
        72,
        73,
        74,
        75,
        76,
        77,
        78,
        79,
        80,
        81,
        82,
        83,
        84,
        85,
        86,
        87,
        88,
        89,
        90,
        91,
    ]
    c.add_argument(
        "stages",
        nargs="*",
        type=int,
        help="one or more research stages, 71 for the optional PDF test",
    )
    c.add_argument(
        "--all",
        action="store_true",
        help="all research tests excluding the optional build and historical replays",
    )
    args = p.parse_args()
    if args.task == "examples":
        return examples()
    if args.all and args.stages:
        p.error("give stage numbers or --all")
    selected = available if args.all else (args.stages or (43, 69, 70))
    for n in selected:
        if n not in available + [71]:
            p.error("no research command for stage " + str(n))
    command("stage42/score.py")
    for n in selected:
        check(n)
    print(
        "Verified",
        len(selected),
        "stage" if len(selected) == 1 else "stages",
        flush=True,
    )


if __name__ == "__main__":
    main()
