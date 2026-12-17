#!/bin/bash --login
#SBATCH --job-name=l4parsac
#SBATCH --partition=cpu
#SBATCH --nodes=8
#SBATCH --ntasks-per-node=64
#SBATCH --cpus-per-task=1
#SBATCH --exclusive
#SBATCH --hint=nomultithread
#SBATCH --time=24:00:00
#SBATCH --signal=B:USR1@240

# parsac differential evolution across several nodes (mpi4py.futures). One task per core; task 0 runs
# calibrate.py and differential evolution, the others run GOTM station jobs (parsac submits one job per
# station, so one parameter set = 4 jobs of SPINUP cycles each).
#
# Run directory on Scylla: /scyllapfs/scratch/rict/run/L4_parsac (submit from its root). After the Morris screen:
#   test first:  sbatch --nodes=2 --time=01:00:00 --export=ALL,VARIANT=v4,TAG=cal1,MAXGEN=2 slurm/calibrate_mpi.sbatch
#   sbatch --export=ALL,VARIANT=v4,TAG=cal1 slurm/calibrate_mpi.sbatch
# STATIONS default L4; both stations (one parameter set): STATIONS=L4+E1 (needs setups/E1/restart_<VARIANT>.ncr).
# PARAMS default parsac/cal1_v4_params.txt (30); TARGETS default base+phyto+zoo+bact+viab+comp ('+' separates; drop
#   +comp to leave out the composition ratios).
#   continue a finished run (checkpoint in results/): add MAXGEN=<total>,EXTRA="--reopen --strategy best" (needs CHUNK)
#   warm start from an earlier run: EXTRA="--init-from results/calibrate_<run>.results.db --init-frac 0.5"
#
# LAUNCH=mpirun (default) is the pattern that worked on Scylla (submit_parsac_L4_v4.sh): one process started with
#   mpirun, which spawns the workers (MPI_Comm_spawn, I_MPI_SPAWN=on).
# LAUNCH=srun starts all tasks at once with "python -m mpi4py.futures": rank 0 runs the script, the rest serve as
#   workers. Needs mpi4py built against Scylla's MPI with Slurm PMI support; try it on 2 nodes first.
#
# Cost (L4, SPINUP 1 = one 8-year run, ~3.5 min per set here; ~25 parameters after the screen): 8 nodes = 511
#   workers; POPFACTOR 10 = 250 sets = 1 round per generation, ~4 min; 80 generations ~5-6 h. (Lake Erie, for
#   comparison: 39 parameters x 4 stations x 2 cycles of one year, 80 generations ~3-5 h.)
#
# Chunks (CHUNK=<minutes>): the job stops before a generation that would end later than CHUNK minutes after its
# start, saves the DE state (results/calibrate_<variant>.de.npz) and submits the next chunk, which resumes exactly
# where it stopped (no re-evaluation). Each chunk costs ~1-3 min of start-up (worker spawn, median run). Give the
# job time accordingly; the resubmission uses the same --time (JOB_TIME) and node count:
#   sbatch --time=00:30:00 --export=ALL,VARIANT=v4,TAG=cal1,CHUNK=25,JOB_TIME=00:30:00 slurm/calibrate_mpi.sbatch
# The initial population is also chunk-safe (2026-12-12): it is drawn once (results/calibrate_<run>.init.npy), each
# finished member goes to the database, and if the chunk budget runs out first the job pauses and the next chunk
# evaluates only the members still missing. Progress: sqlite3 results/calibrate_<run>.results.db
#   "select count(*), sum(lnl is null) from results where generation = 0"
# EXTRA must not contain commas (it travels in --export). FRESH=1 deletes the old state and database at the first chunk. MAX_CHUNKS (default 40) stops runaway chains.
# To stop a chain: scancel the pending job; to continue later, submit again with the same settings (no FRESH).
#
# GOTM_EXE, SPINUP_N and SPINUP_RESTART are exported HERE: calibrate.py also sets them, but only in its own
# process, and workers on other nodes would not see them.

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
source slurm/env_scylla.sh
ulimit -s unlimited

NT=$((SLURM_NNODES * SLURM_NTASKS_PER_NODE))
W=$((NT - 1))                                     # one core for task 0 (calibrate.py)
SPINUP=${SPINUP:-1}
PARAMS=${PARAMS:-parsac/cal1_v4_params.txt}
RUN=${VARIANT:?set VARIANT}${TAG:+_$TAG}               # database/marker name: calibrate_<variant>[_<tag>]
CATALOGUE=${CATALOGUE:-parameters_v2.csv}
PAUSED=results/calibrate_${RUN}.paused
FINISHED=results/calibrate_${RUN}.finished
FAILED=results/calibrate_${RUN}.failed
rm -f "$PAUSED" "$FINISHED" "$FAILED"
chmod +x parsac/gotm_spinup.sh tools/node_status.sh   # copies can lose the execute bit (job 16458)

export MPI4PY_FUTURES_MAX_WORKERS=$W               # parsac's switch to distributed mode
export I_MPI_SPAWN=on
export GOTM_EXE="$PWD/bin/gotm"
export SPINUP_N=$SPINUP
export SPINUP_RESTART=restart_init.ncr
export OMP_NUM_THREADS=1
# Limit per GOTM run (seconds; 0 = none): a stuck or very slow parameter set is killed and counts as failed instead of
# holding up the whole population. One 8-year L4 run takes ~4.5 min alone, so 1200 s leaves a wide margin.
export GOTM_TIMEOUT=${GOTM_TIMEOUT:-1200}
[ "$GOTM_TIMEOUT" = 0 ] && unset GOTM_TIMEOUT
# logs of failed GOTM runs are kept here (the run folders are removed at the end of the job)
export GOTM_FAILED_DIR=${GOTM_FAILED_DIR:-$PWD/results/gotm_failed/job${SLURM_JOB_ID:-$$}}
# Worker run folders (2026-12-06). parsac makes one temporary folder per worker and station with tempfile.mkdtemp
# and deletes it only when the worker's Python exits cleanly (atexit). Every chunk here ends with os._exit or a
# killed MPI (watchdog below), so the folders were never removed. With no usable TMPDIR on the compute nodes,
# tempfile fell back to the working directory: >6000 parsac_* folders piled up in the repository root on
# /scyllapfs until writes failed with "No space left on device" (v29 chunks 7-9: 16 % of the standard and 35 % of
# the P4mixo runs). Now each job gets its own folder under work/tmp (or PARSAC_TMP), removed when the job ends;
# folders of jobs that are no longer in the queue (killed at the time limit) are removed at the next start.
TMPROOT=${PARSAC_TMP:-$PWD/work/tmp}
mkdir -p "$TMPROOT"
for d in "$TMPROOT"/job*; do
  [ -d "$d" ] || continue
  [ -n "$(squeue -h -j "${d##*/job}" 2>/dev/null)" ] || rm -rf "$d"
done
# Node-local run folders (2026-12-13, default): job 16476 showed the GOTM runs at 7 % CPU, most of them in state D
# (waiting on /scyllapfs), with 63-64 runs per node each copying the setup folder and writing its output there.
# NODE_TMP (default /dev/shm, the RAM disk of each node; ~25 MB per run folder) holds the run folders instead; it is
# created on every node and removed at the end (and stale folders of earlier killed jobs of this user are removed at
# the start). NODE_TMP= (empty) goes back to $TMPROOT on the shared file system.
NODE_TMP=${NODE_TMP-/dev/shm}
nodes_do() { timeout 120 srun --overlap --nodes="$SLURM_NNODES" --ntasks-per-node=1 --cpus-per-task=1 bash -c "$1"; }
U=$(id -u)
if [ -n "$NODE_TMP" ] && nodes_do "for d in $NODE_TMP/parsac_${U}_job*; do [ \"\$d\" = $NODE_TMP/parsac_${U}_job$SLURM_JOB_ID ] || rm -rf \"\$d\"; done; mkdir -p $NODE_TMP/parsac_${U}_job$SLURM_JOB_ID && test -w $NODE_TMP/parsac_${U}_job$SLURM_JOB_ID"; then
  export TMPDIR="$NODE_TMP/parsac_${U}_job$SLURM_JOB_ID"
  trap 'nodes_do "rm -rf $TMPDIR" || true' EXIT
  echo "run folders on each node in $TMPDIR (free: $(df -h --output=avail "$NODE_TMP" | tail -1 | tr -d ' '))"
else
  [ -n "$NODE_TMP" ] && echo "WARNING: $NODE_TMP not usable on all nodes; run folders on the shared file system"
  export TMPDIR="$TMPROOT/job${SLURM_JOB_ID:-$$}"
  mkdir -p "$TMPDIR"
  trap 'rm -rf "$TMPDIR"' EXIT
fi
n_old=$(find . -maxdepth 1 -name 'parsac_*' -type d 2>/dev/null | wc -l)
[ "$n_old" -gt 0 ] && echo "WARNING: $n_old parsac_* folders left in $PWD by earlier runs (safe to delete when no job runs)"
# Fabric for the MPI traffic (parameter sets and results: small). Intel MPI's default mlx/UCX provider failed
# when spawning workers on other nodes (job 15799: "UCX ERROR ... no remote ep address", segfault of rank 0), so
# use TCP unless told otherwise. Override, e.g. FI_PROVIDER=verbs or mlx; I_MPI_DEBUG=5 prints what MPI picked.
export I_MPI_FABRICS=${I_MPI_FABRICS:-shm:ofi}
export FI_PROVIDER=${FI_PROVIDER:-tcp}
# use the libfabric that ships with Intel MPI, not one from the conda env (job of 2026-12-03: libfabric 2.7.0, psm3)
export I_MPI_OFI_LIBRARY_INTERNAL=${I_MPI_OFI_LIBRARY_INTERNAL:-1}
# one worker per physical core: Intel MPI's default pinning put two workers on each of 32 cores (hyperthread
# pairs 0/64, 1/65, ...) and left the other 32 cores idle (test job of 2026-12-03)
export I_MPI_PIN_PROCESSOR_LIST=${I_MPI_PIN_PROCESSOR_LIST:-allcores}
# HDF5 file locking on the parallel file system: every GOTM run writes its NetCDF-4 (HDF5) output under work/tmp on
# /scyllapfs; with 60+ runs per node, lock calls on that file system can stall the runs (job 16465: 127 runs together
# took >23 min each against ~4.5 min for one alone). Each run has its own files, so locking is not needed.
export HDF5_USE_FILE_LOCKING=${HDF5_USE_FILE_LOCKING:-FALSE}
echo "FI_PROVIDER=$FI_PROVIDER I_MPI_FABRICS=$I_MPI_FABRICS I_MPI_OFI_LIBRARY_INTERNAL=$I_MPI_OFI_LIBRARY_INTERNAL"
[ -x "$GOTM_EXE" ] || { echo "no GOTM executable at $GOTM_EXE: run build.sh first" >&2; exit 1; }

ARGS=(parsac/calibrate.py --variant "${VARIANT:?set VARIANT}" --params "$PARAMS"
      --workers "$W" --maxgen "${MAXGEN:-80}" --popfactor "${POPFACTOR:-9.8}" --spinup "$SPINUP"
      --catalogue "$CATALOGUE" --targets "${TARGETS:-base+phyto+zoo+bact+viab+comp}" --stations "${STATIONS:-L4}"
      ${TAG:+--tag "$TAG"} ${EXTRA:-})
# Which MPI is in use: mpirun (first on PATH: the conda env comes after the modules, so a conda MPI wins) and the
# library mpi4py is linked to must be the same MPI, or the worker spawn fails.
echo "mpirun: $(command -v mpirun) | srun: $(command -v srun)"
python -c "import mpi4py; from mpi4py import MPI; print('mpi4py', mpi4py.__version__, mpi4py.get_config()); print(MPI.Get_library_version().splitlines()[0])" || true
echo "$(date) ${LAUNCH:-mpirun}: $SLURM_NNODES nodes, $W workers; ${ARGS[*]}"

N=${CHUNK_N:-0}
if [ -n "${CHUNK:-}" ]; then
  ARGS+=(--chunk "$CHUNK")
  [ "$N" = 0 ] && [ "${FRESH:-0}" = 1 ] && ARGS+=(--fresh)
  echo "chunk $N, budget $CHUNK min"
fi

rc=0
case "${LAUNCH:-mpirun}" in
  mpirun) mpirun -n 1 python "${ARGS[@]}" & ;;
  srun)   srun -n "$NT" --cpu-bind=cores python -m mpi4py.futures "${ARGS[@]}" & ;;
  *) echo "LAUNCH must be mpirun or srun" >&2; exit 1 ;;
esac
pid=$!
# Progress report every REPORT_EVERY seconds (default 600; 0 = off), written to this job's output: results in the
# database per generation, and wall/CPU time of the GOTM runs whose logs are in this job's run folders ($TMPDIR;
# tools/run_times.py). Also printed once at the end. Shows whether runs are slow (CPU), waiting (wall >> CPU) or
# not being started (few runs started per 10 min).
DB=results/calibrate_${RUN}.results.db
report() {
  echo "---- $(date +%H:%M:%S) progress ($SECONDS s into the job)"
  python - "$DB" <<'PYEOF' || true
import sqlite3, sys, os
if os.path.isfile(sys.argv[1]):
    c = sqlite3.connect(f"file:{sys.argv[1]}?mode=ro", uri=True, timeout=30)
    cols = [r[1] for r in c.execute("pragma table_info(results)")]
    ex = ("sum(case when exception is not null and exception not like '%Cancelled%' then 1 else 0 end), "
          "sum(case when exception like '%Cancelled%' then 1 else 0 end)" if "exception" in cols else "0, 0")
    for g, n, bad, canc in c.execute(f"select generation, count(*), {ex} from results group by generation "
                                     "order by generation desc limit 3"):
        print(f"  database: generation {g}: {n - canc} runs done ({bad} failed), {canc} cancelled at earlier pauses")
PYEOF
  # per node: run times from the GOTM logs in the run folders (tools/run_times.py; the folders may be node-local)
  # and what the GOTM processes are doing (CPU use, cores, process states; tools/node_status.sh)
  for n in $(scontrol show hostnames "$SLURM_JOB_NODELIST"); do
    timeout 90 srun --overlap --nodes=1 --ntasks=1 --cpus-per-task=1 -w "$n" bash -c \
      "python tools/run_times.py '$TMPDIR' 2>&1 | sed 's/^/  $n /'; bash tools/node_status.sh" 2>/dev/null \
      || echo "  $n: node status not available"
  done
}
REPORT_EVERY=${REPORT_EVERY:-600}
trap 'echo "$(date) time limit near (USR1)"; report' USR1
next_report=$((SECONDS + REPORT_EVERY))
while kill -0 "$pid" 2>/dev/null; do
  if [ "$REPORT_EVERY" -gt 0 ] && [ "$SECONDS" -ge "$next_report" ]; then report; next_report=$((SECONDS + REPORT_EVERY)); fi
  if [ -f "$PAUSED" ] || [ -f "$FINISHED" ] || [ -f "$FAILED" ]; then
    for _ in $(seq 12); do kill -0 "$pid" 2>/dev/null || break; sleep 5; done
    kill -0 "$pid" 2>/dev/null && { echo "$(date) calibrate.py done; stopping MPI"; kill -TERM "$pid" || true; sleep 10; kill -KILL "$pid" 2>/dev/null || true; }
    break
  fi
  sleep 10
done
wait "$pid" || rc=$?
[ -f "$FINISHED" ] && rc=0
if [ -f "$FAILED" ]; then echo "calibrate.py failed: $(cat "$FAILED") (traceback above); not resubmitting"; rc=1; fi
echo "$(date) exit $rc after $SECONDS s"
[ "$REPORT_EVERY" -gt 0 ] && report

if [ -n "${CHUNK:-}" ] && [ ! -f "$FAILED" ] && { [ "$rc" = 99 ] || [ -f "$PAUSED" ]; }; then   # paused: queue the next chunk
  if [ $((N + 1)) -ge "${MAX_CHUNKS:-40}" ]; then echo "MAX_CHUNKS reached; resubmit by hand to continue"; exit 0; fi
  sbatch --nodes="$SLURM_NNODES" --time="${JOB_TIME:-00:30:00}" \
    --export=ALL,VARIANT="$VARIANT",TAG="${TAG:-}",CATALOGUE="$CATALOGUE",PARAMS="$PARAMS",TARGETS="${TARGETS:-}",STATIONS="${STATIONS:-L4}",MAXGEN="${MAXGEN:-80}",POPFACTOR="${POPFACTOR:-9.8}",SPINUP="$SPINUP",EXTRA="${EXTRA:-}",LAUNCH="${LAUNCH:-mpirun}",FI_PROVIDER="$FI_PROVIDER",I_MPI_FABRICS="$I_MPI_FABRICS",I_MPI_PIN_PROCESSOR_LIST="$I_MPI_PIN_PROCESSOR_LIST",CHUNK="$CHUNK",GOTM_TIMEOUT="${GOTM_TIMEOUT:-0}",JOB_TIME="${JOB_TIME:-00:30:00}",MAX_CHUNKS="${MAX_CHUNKS:-40}",CHUNK_N=$((N + 1)),FRESH=0 \
    "$SLURM_SUBMIT_DIR/slurm/calibrate_mpi.sbatch"
  exit 0
fi
[ "$rc" = 0 ] || exit "$rc"
python parsac/monitor.py --variant "$VARIANT" --db "results/calibrate_${RUN}.results.db" --out "results/monitor_${RUN}" || true
