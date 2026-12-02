#!/usr/bin/env python3
"""Memory-guarded sequential runner for majrun.py (stage36 rule: one heavy process, <= 1.5 GB).
Usage: python3 guard36.py JOBFILE LOG [--job-gb 1.5] [--script majrun.py]
Each job line: arguments of majrun.py.  A job above the cap is killed and logged CAPPED (rerun it chunked).
No job starts while the system has less than 25 % free memory (memory_pressure)."""
import subprocess, sys, time, re
from pathlib import Path

HERE = Path(__file__).resolve().parent
LOGS = HERE / "joblogs"
LOGS.mkdir(exist_ok=True)


def rss_gb(pid):
    out = subprocess.run(["ps", "-o", "rss=", "-p", str(pid)], capture_output=True, text=True).stdout.strip()
    return int(out) / 1e6 if out else 0.0


def free_pct():
    out = subprocess.run(["memory_pressure"], capture_output=True, text=True).stdout
    m = re.search(r"free percentage:\s+(\d+)%", out)
    return int(m.group(1)) if m else 100


def main():
    jobfile, log = sys.argv[1], sys.argv[2]
    cap = float(sys.argv[sys.argv.index("--job-gb") + 1]) if "--job-gb" in sys.argv else 1.5
    script = sys.argv[sys.argv.index("--script") + 1] if "--script" in sys.argv else "majrun.py"
    jobs = [l.split() for l in open(jobfile) if l.strip() and not l.startswith("#")]
    L = open(log, "a", buffering=1)
    L.write(f"guard36 start: {len(jobs)} jobs, cap {cap} GB\n")
    for j in jobs:
        while free_pct() < 25:
            L.write("waiting: free memory < 25 %\n"); time.sleep(30)
        fo = open(LOGS / ("_".join(j).replace(":", "-") + ".log"), "w")
        t0 = time.time()
        p = subprocess.Popen(["python3", script] + j, cwd=HERE, stdout=fo, stderr=subprocess.STDOUT, text=True)
        peak, capped = 0.0, False
        while p.poll() is None:
            r = rss_gb(p.pid)
            peak = max(peak, r)
            if r > cap:
                p.kill(); p.wait(); capped = True
                break
            time.sleep(0.5)
        fo.close()
        last = [x for x in open(fo.name).read().strip().splitlines() if "Warn" not in x]
        if capped:
            L.write(f"CAPPED at {peak:.2f} GB after {time.time() - t0:.0f}s  {' '.join(j)}\n")
        else:
            L.write(f"done rc={p.returncode} {time.time() - t0:.0f}s peak {peak:.2f} GB  {' '.join(j)}  "
                    f"{last[-1] if last else ''}\n")
    L.write("ALLDONE\n")


if __name__ == "__main__":
    main()
