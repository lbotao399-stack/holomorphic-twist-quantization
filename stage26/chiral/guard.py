#!/usr/bin/env python3
"""Memory-guarded job runner (the machine is shared: 24 GB, no swap growth allowed).

Usage: python3 guard.py JOBFILE LOG [--par P] [--job-gb G] [--total-gb T]
Each line of JOBFILE is the argument list of srun.py.  At most P jobs run at once; a job whose RSS exceeds G GB is
killed (logged as CAPPED); no new job starts while the summed RSS of running jobs exceeds T - G GB or while the system
has less than 4 GB free+inactive memory.  RSS is sampled every 2 s with ps.
"""
import subprocess, sys, time, re
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUTDIR = HERE / "joblogs"
OUTDIR.mkdir(exist_ok=True)


def rss_gb(pid):
    try:
        out = subprocess.run(["ps", "-o", "rss=", "-p", str(pid)], capture_output=True, text=True).stdout.strip()
        return int(out) / 1e6 if out else 0.0
    except Exception:
        return 0.0


def free_gb():
    out = subprocess.run(["vm_stat"], capture_output=True, text=True).stdout
    page = 16384
    m = re.search(r"page size of (\d+) bytes", out)
    if m:
        page = int(m.group(1))
    tot = 0
    for key in ("Pages free", "Pages inactive", "Pages speculative", "Pages purgeable"):
        mm = re.search(key + r":\s+(\d+)", out)
        if mm:
            tot += int(mm.group(1))
    return tot * page / 1e9


def main():
    args = sys.argv[1:]
    jobfile, log = args[0], args[1]
    opt = dict(par=3, job=5.0, total=12.0)
    for i, a in enumerate(args):
        if a == "--par": opt["par"] = int(args[i + 1])
        if a == "--job-gb": opt["job"] = float(args[i + 1])
        if a == "--total-gb": opt["total"] = float(args[i + 1])
    jobs = [l.split() for l in open(jobfile) if l.strip()]
    running = {}
    L = open(log, "a", buffering=1)
    L.write(f"guard start: {len(jobs)} jobs, par {opt['par']}, cap {opt['job']} GB/job, {opt['total']} GB total\n")
    peak = {}
    while jobs or running:
        for p, (j, t0) in list(running.items()):
            r = rss_gb(p.pid)
            peak[p.pid] = max(peak.get(p.pid, 0), r)
            if p.poll() is not None:
                p.fo.close()
                out = open(p.fo.name).read().strip().splitlines()
                last = [x for x in out if not x.startswith("Warn") and "Warning" not in x]
                L.write(f"done rc={p.returncode} {time.time() - t0:.0f}s peak {peak[p.pid]:.2f} GB  {' '.join(j)}  "
                        f"{last[-1] if last else ''}\n")
                del running[p]
            elif r > opt["job"]:
                p.kill(); p.wait(); p.fo.close()
                L.write(f"CAPPED at {r:.2f} GB after {time.time() - t0:.0f}s  {' '.join(j)}\n")
                del running[p]
        tot = sum(rss_gb(p.pid) for p in running)
        while jobs and len(running) < opt["par"] and tot < opt["total"] - opt["job"] and free_gb() > 4.0:
            j = jobs.pop(0)
            fo = open(OUTDIR / ("_".join(j).replace(":", "-") + ".log"), "w")
            p = subprocess.Popen(["python3", "srun.py"] + j, cwd=HERE, stdout=fo, stderr=subprocess.STDOUT, text=True)
            p.fo = fo
            running[p] = (j, time.time())
            L.write(f"start {' '.join(j)}\n")
            tot += 0.5
        time.sleep(2)
    L.write("ALLDONE\n")


if __name__ == "__main__":
    main()
