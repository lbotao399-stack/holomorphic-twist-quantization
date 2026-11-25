#!/usr/bin/env python3
"""Build the monograph, including on TeX Live installations without ls-R files.

Uses installed TeX resources only.  No package download, privilege escalation,
source rewriting, or system TeX configuration change is performed.  Auxiliary
files go to a temporary build directory; the target PDF is replaced only after
successful passes and reference checks.

Typical invocation from the repository root:
    python stage22/build_monograph.py
"""

from __future__ import annotations

import argparse
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile


def locate(name: str, env: dict[str, str]) -> str:
    if not shutil.which("kpsewhich"):
        return ""
    result = subprocess.run(
        ["kpsewhich", name], env=env, text=True, capture_output=True, check=False
    )
    return result.stdout.strip() if result.returncode == 0 else ""


def prepend(env: dict[str, str], name: str, entries: list[str]) -> None:
    # A final empty path element preserves Kpathsea's configured defaults.
    env[name] = os.pathsep.join(entries + [env.get(name, "")])


def prepare_environment(
    texmf: Path | None, build: Path, format_dir: Path | None
) -> dict[str, str]:
    env = os.environ.copy()
    if texmf:
        roots = {
            "TEXINPUTS": "tex",
            "TFMFONTS": "fonts/tfm",
            "VFFONTS": "fonts/vf",
            "T1FONTS": "fonts/type1",
            "TTFONTS": "fonts/truetype",
            "OPENTYPEFONTS": "fonts/opentype",
            "ENCFONTS": "fonts/enc",
            "TEXFONTMAPS": "fonts/map",
        }
        for name, relative in roots.items():
            entries = [str(texmf / relative) + "//"]
            if name == "TEXINPUTS":
                entries.insert(0, ".")
            prepend(env, name, entries)
    prepend(env, "TEXFORMATS", [str(format_dir or build)])

    if not locate("pdftex.map", env) and texmf:
        # These are installed PDF-compatible maps for the document's standard
        # Computer Modern, Palatino/Pazo and script-symbol fonts.  Prefer the
        # embedded URW Type-1 mappings over unembedded PS-base font mappings.
        relative_maps = [
            "tetex/ps2pk35.map",
            "tetex/pdftex35.map",
            "amsfonts/cm.map",
            "amsfonts/cmextra.map",
            "amsfonts/euler.map",
            "amsfonts/latxfont.map",
            "amsfonts/symbols.map",
            "amsfonts/cyrillic.map",
            "psnfss/pazo.map",
            "psnfss/fpls.map",
            "rsfs/rsfs.map",
        ]
        mappings: dict[str, str] = {}
        for relative in relative_maps:
            path = texmf / "fonts/map/dvips" / relative
            if not path.is_file():
                continue
            # TeX map comments can contain form-feed characters.  splitlines()
            # would split such a comment and turn its heading into a fake font.
            for line in path.read_text(errors="replace").split("\n"):
                line = line.strip()
                if line and not line.startswith(("%", "#", ";")):
                    mappings.setdefault(line.split()[0], line)
        if not mappings:
            raise RuntimeError("No usable installed font maps were found")
        (build / "pdftex.map").write_text("\n".join(mappings.values()) + "\n")
        prepend(env, "TEXFONTMAPS", [str(build)])

    if not locate("pdflatex.fmt", env):
        if not shutil.which("pdftex") or not locate("pdflatex.ini", env):
            raise RuntimeError("An installed pdfTeX/LaTeX format source is required")
        print("Generating a private pdflatex format from installed resources", flush=True)
        result = subprocess.run(
            ["pdftex", "-ini", "-etex", "-interaction=nonstopmode",
             "-halt-on-error", "-jobname=pdflatex", "pdflatex.ini"],
            cwd=build, env=env, text=True, capture_output=True, check=False,
        )
        (build / "format.stdout.log").write_text(result.stdout + result.stderr)
        if result.returncode or not (build / "pdflatex.fmt").exists():
            raise RuntimeError("Private format generation failed:\n" + result.stdout[-5000:])
        prepend(env, "TEXFORMATS", [str(build)])
    return env


def main() -> None:
    repo = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", nargs="?", type=Path, default=repo / "monograph/main.tex")
    parser.add_argument("--output", type=Path, help="Target PDF (default: next to source)")
    parser.add_argument("--texmf-dist", type=Path, help="Installed texmf-dist resource tree")
    parser.add_argument("--format-dir", type=Path, help="Directory containing an existing pdflatex.fmt")
    parser.add_argument("--build-dir", type=Path, help="Keep build intermediates in this directory")
    parser.add_argument("--passes", type=int, default=3)
    parser.add_argument("--allow-unresolved", action="store_true", help="Only for isolated-section syntax checks")
    args = parser.parse_args()

    source = args.source.resolve()
    if not source.is_file():
        parser.error(f"Source does not exist: {source}")
    if args.passes < 2:
        parser.error("At least two LaTeX passes are required")
    output = (args.output or source.with_suffix(".pdf")).resolve()
    build = (args.build_dir or Path(tempfile.mkdtemp(prefix="holomorphic-twist-tex-"))).resolve()
    build.mkdir(parents=True, exist_ok=True)
    texmf = args.texmf_dist
    if texmf is None:
        for candidate in (Path("/usr/share/texlive/texmf-dist"), Path("/usr/local/texlive/texmf-dist")):
            if candidate.is_dir():
                texmf = candidate
                break
    print(f"Build directory: {build}", flush=True)
    env = prepare_environment(texmf, build, args.format_dir)
    executable = shutil.which("pdflatex")
    if executable is None:
        raise RuntimeError("pdflatex is not installed")

    for run in range(1, args.passes + 1):
        print(f"LaTeX pass {run}/{args.passes}", flush=True)
        result = subprocess.run(
            [executable, "-interaction=nonstopmode", "-halt-on-error",
             "-file-line-error", f"-output-directory={build}", str(source)],
            cwd=source.parent, env=env, text=True, capture_output=True, check=False,
        )
        (build / f"run-{run}.stdout.log").write_text(result.stdout + result.stderr)
        if result.returncode:
            raise RuntimeError(f"LaTeX pass {run} failed:\n" + result.stdout[-8000:])

    log = (build / f"{source.stem}.log").read_text(errors="replace")
    unresolved = [line for line in log.splitlines()
                  if re.search(r"(?:Reference|Citation).*undefined|undefined references|multiply defined", line)]
    if unresolved and not args.allow_unresolved:
        raise RuntimeError("Unresolved or multiply defined references:\n" + "\n".join(unresolved))
    if "Rerun to get cross-references right" in log and not args.allow_unresolved:
        raise RuntimeError("Cross-references still need another pass; rerun with --passes 4")
    built_pdf = build / f"{source.stem}.pdf"
    if not built_pdf.is_file():
        raise RuntimeError("LaTeX completed without producing the expected PDF")
    output.parent.mkdir(parents=True, exist_ok=True)
    if built_pdf != output:
        shutil.copy2(built_pdf, output)
    print(f"PDF written: {output}")
    print(f"Overfull boxes: {log.count('Overfull ')}; unresolved references: {len(unresolved)}")
    print(f"Final log: {build / (source.stem + '.log')}")


if __name__ == "__main__":
    main()
