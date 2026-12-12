"""Wall-clock and CPU time of the GOTM runs of a calibration/screen job, from the gotm_cycle*.log files that
gotm_spinup.sh leaves in the worker folders (work/tmp/job<ID>/..., or any folder given).

  wall >> CPU  -> the runs wait: too many processes per core (pinning) or file-system contention
  CPU large    -> the model itself is slow (compiler flags, denormals, a slow node)
  'running'    -> logs with no 'GOTM finished' line: runs still going or killed, with the time since they started

Usage (repository root on Scylla):  python tools/run_times.py work/tmp            (all job folders)
                                    python tools/run_times.py work/tmp/job16500   (one job)
"""
import re, sys, os, datetime
from pathlib import Path
import numpy as np

root = Path(sys.argv[1] if len(sys.argv) > 1 else 'work/tmp')
T = re.compile(r'GOTM (started|finished) on (\d{4}/\d\d/\d\d) at (\d\d:\d\d:\d\d)')
C = re.compile(r'CPU time:\s+([0-9.]+)')
done, running, per_job = [], [], {}
for f in root.rglob('gotm_cycle*.log'):
    txt = f.read_text(errors='ignore')
    t = {k: datetime.datetime.strptime(d + ' ' + h, '%Y/%m/%d %H:%M:%S') for k, d, h in T.findall(txt)}
    job = next((p for p in f.parts if p.startswith('job')), '?')
    if 'started' not in t:
        continue
    if 'finished' in t:
        cpu = C.search(txt)
        rec = ((t['finished'] - t['started']).total_seconds(), float(cpu.group(1)) if cpu else np.nan, t['started'])
        done.append(rec); per_job.setdefault(job, []).append(rec)
    else:
        mt = datetime.datetime.fromtimestamp(f.stat().st_mtime)
        running.append(((mt - t['started']).total_seconds(), t['started']))
if not done and not running:
    sys.exit(f'no gotm_cycle*.log under {root}')
for job, r in sorted(per_job.items()):
    w = np.array([x[0] for x in r]); c = np.array([x[1] for x in r]); s = sorted(x[2] for x in r)
    print(f'{job}: {len(r)} finished runs; wall median {np.median(w)/60:.1f} min (10-90 %: {np.percentile(w,10)/60:.1f}-'
          f'{np.percentile(w,90)/60:.1f}); CPU median {np.nanmedian(c)/60:.1f} min; wall/CPU {np.nanmedian(w/c):.1f}; '
          f'first start {s[0]:%H:%M:%S}, last start {s[-1]:%H:%M:%S}')
if running:
    e = np.array([x[0] for x in running])
    print(f'unfinished logs: {len(running)}; time from start to last log write: median {np.median(e)/60:.1f} min, '
          f'max {e.max()/60:.1f} min')
starts = sorted([x[2] for x in done] + [x[1] for x in running])
if starts:
    b = {}
    for s in starts:
        k = s.replace(minute=s.minute // 10 * 10, second=0); b[k] = b.get(k, 0) + 1
    print('runs started per 10 min: ' + ', '.join(f'{k:%H:%M} {n}' for k, n in sorted(b.items())))
