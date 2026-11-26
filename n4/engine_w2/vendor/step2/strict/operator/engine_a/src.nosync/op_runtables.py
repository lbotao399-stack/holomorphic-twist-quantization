"""run the F8 tables for a list of (generator, n) [pairs: all 45 or field/ghost only]; resumable (chunk cache)"""
import sys, time, json, os
import op_common as C, op_tables as T
FIELD15 = ['AV|AV', 'AV|AW', 'AV|lamP', 'AV|lamM', 'AV|c', 'AW|AW', 'AW|lamP', 'AW|lamM', 'AW|c', 'lamP|lamP',
           'lamP|lamM', 'lamP|c', 'lamM|lamM', 'lamM|c', 'c|c']


def progress(msg):
    with open(os.path.join(C.HERE, 'PROGRESS.txt'), 'a') as f:
        f.write('%s tables: %s\n' % (time.strftime('%Y-%m-%d %H:%M:%S'), msg))


def run(jobs, log=print):
    cen = T.census()
    for (g, n, which) in jobs:
        pairs = T.PAIRS45 if which == 'all' else FIELD15
        t0 = time.time()
        rows = 0
        for p in pairs:
            c = T.run_chunk(g, n, p, cen, orderings=(2 if n == 0 else 1))
            rows += len(c['rows'])
            if C.rss_mb() > 1400:
                raise MemoryError('RSS above 1.4 GB')
        msg = '%s n=%d (%s pairs): %d rows, %.0f s, maxrss %.0f MB' % (g, n, which, rows, time.time() - t0, C.maxrss_mb())
        log(msg); progress(msg)


if __name__ == '__main__':
    jobs = []
    for spec in sys.argv[1:]:
        g, n, w = spec.split(':')
        jobs.append((g, int(n), w))
    run(jobs)
