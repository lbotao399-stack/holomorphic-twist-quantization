#!/usr/bin/env python3
"""Run one engine job under a memory guard (stage36 brief: one heavy process, <= 1.5 GB resident).

Usage: python3 guard.py LOGFILE CAP_MB -- command args...
Waits while the system-wide free memory (memory_pressure) is below 25 %, then starts the command with stdout/stderr
to LOGFILE, polls its resident set size every 2 s, kills it if RSS exceeds CAP_MB, and appends one status line
(peak RSS, wall time, exit code or KILLED) to out/guard.log.
"""
import os, subprocess, sys, time, re
from pathlib import Path

HERE = Path(__file__).resolve().parent


def free_percent():
    try:
        out = subprocess.run(["memory_pressure"], capture_output=True, text=True, timeout=30).stdout
        m = re.search(r"free percentage:\s*(\d+)%", out)
        return int(m.group(1)) if m else 100
    except Exception:
        return 100


def rss_mb(pid):
    try:
        out = subprocess.run(["ps", "-o", "rss=", "-p", str(pid)], capture_output=True, text=True).stdout.strip()
        return int(out) / 1024 if out else 0.0
    except Exception:
        return 0.0


def main():
    log, cap = sys.argv[1], float(sys.argv[2])
    cmd = sys.argv[sys.argv.index("--") + 1:]
    while free_percent() < 25:
        time.sleep(30)
    t0 = time.time()
    with open(log, "w") as fh:
        p = subprocess.Popen(cmd, stdout=fh, stderr=subprocess.STDOUT, cwd=str(HERE))
        peak, status = 0.0, None
        while True:
            pid, st, ru = os.wait4(p.pid, os.WNOHANG)
            if pid:
                peak = max(peak, ru.ru_maxrss / 2 ** 20)          # macOS: bytes
                status = f"exit {os.waitstatus_to_exitcode(st)}"
                break
            r = rss_mb(p.pid)
            peak = max(peak, r)
            if r > cap:
                p.kill()
                os.wait4(p.pid, 0)
                status = f"KILLED (rss {r:.0f} MB > cap {cap:.0f} MB)"
                break
            time.sleep(2)
    line = f"{time.strftime('%H:%M:%S')} {' '.join(cmd)} | {status} | peak {peak:.0f} MB | {time.time() - t0:.0f} s\n"
    with open(HERE / "out" / "guard.log", "a") as fh:
        fh.write(line)
    print(line, end="")


if __name__ == "__main__":
    main()
