#!/bin/bash
# Run GOTM N times over the same forcing year, each run restarting from the previous run's
# final state (restart.nc). The output files left in the folder are those of the last cycle.
#   usage: gotm_spinup.sh [extra gotm args]      (run inside a GOTM setup folder)
# Settings via environment (defaults in brackets):
#   GOTM_EXE    path to the gotm executable  [gotm on PATH]
#   SPINUP_N    total number of cycles, including the final one  [4]
#   SPINUP_KEEP 1 = keep each cycle's parsac_column.nc as parsac_column_cycleK.nc  [0]
#   SPINUP_RESTART  optional restart.nc to start cycle 1 from (e.g. a long pre-spun baseline)
#   GOTM_TIMEOUT    optional limit in seconds for each GOTM cycle (2026-12-12): a run that takes longer is killed and
#                   the parameter set counts as failed, so one stuck or very slow set cannot hold up a generation
#   GOTM_FAILED_DIR optional folder that keeps the last 300 lines of the log of a failed cycle (at most 50 logs), so
#                   the error survives when the run folder is removed (node-local folders, job 16478)
#   SPINUP_STOP     optional stop date for the cycles ("YYYY-MM-DD HH:MM:SS"), e.g. the end of the first year of a
#                   multi-year setup (L4: spin-up over 2011 only; the calibration runs then cover the whole period)
set -e
EXE=${GOTM_EXE:-gotm}
fail() {    # $1 = cycle, $2 = message
    msg="$2"
    if [ -n "$GOTM_FAILED_DIR" ] && [ -f "gotm_cycle$1.log" ]; then
        mkdir -p "$GOTM_FAILED_DIR" 2>/dev/null || true
        if [ "$(ls "$GOTM_FAILED_DIR" 2>/dev/null | wc -l)" -lt 50 ]; then
            f="$GOTM_FAILED_DIR/$(hostname -s)_$$_cycle$1.log"
            { echo "# $(date) $PWD: $2"; tail -n 300 "gotm_cycle$1.log"; } > "$f" 2>/dev/null && msg="$2 (log kept: $f)"
        fi
    fi
    echo "$msg" >&2; exit 1
}
N=${SPINUP_N:-4}
KEEP=${SPINUP_KEEP:-0}
if [ -n "$SPINUP_STOP" ]; then
    sed -E "s/^(  stop:).*/\1 $SPINUP_STOP/" gotm.yaml > gotm_base.yaml
else
    cp gotm.yaml gotm_base.yaml
fi
sed -E 's/^(  load:).*/\1 false/' gotm_base.yaml > gotm_cycle1.yaml
sed -E 's/^(  load:).*/\1 true/'  gotm_base.yaml > gotm_cyclen.yaml
if [ -n "$SPINUP_RESTART" ]; then cp "$SPINUP_RESTART" restart.nc; fi
for ((k=1; k<=N; k++)); do
    if [ $k -eq 1 ] && [ -z "$SPINUP_RESTART" ]; then cfg=gotm_cycle1.yaml; else cfg=gotm_cyclen.yaml; fi
    if [ -n "$GOTM_TIMEOUT" ]; then
        rc=0; timeout -k 30 "$GOTM_TIMEOUT" "$EXE" "$cfg" "$@" > gotm_cycle$k.log 2>&1 || rc=$?
        if [ $rc -eq 124 ] || [ $rc -eq 137 ]; then fail $k "cycle $k stopped after GOTM_TIMEOUT=$GOTM_TIMEOUT s"; fi
        [ $rc -eq 0 ] || fail $k "cycle $k failed (exit $rc), see gotm_cycle$k.log"
    else
        "$EXE" "$cfg" "$@" > gotm_cycle$k.log 2>&1 || fail $k "cycle $k failed, see gotm_cycle$k.log"
    fi
    grep -q "GOTM finished" gotm_cycle$k.log || fail $k "cycle $k did not finish"
    if [ "$KEEP" = "1" ] && [ -f parsac_column.nc ]; then cp parsac_column.nc parsac_column_cycle$k.nc; fi
done
