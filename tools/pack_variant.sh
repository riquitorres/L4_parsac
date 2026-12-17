#!/bin/bash
# Pack a model variant (yaml, spun-up restart, gotm.yaml, forcing, relaxation and obs files, catalogue) into one
# tar.gz, to copy to Scylla by hand when git cannot carry it (*.ncr and results/ are git-ignored), and unpack at the
# root of the cluster copy of the repository (/work/rict/l4-e1-parsac).
#
#   bash tools/pack_variant.sh [VARIANT]          (local repository root)  -> transfer/<VARIANT>_<date>.tar.gz
#   on Scylla, at the repository root:  tar -xzvf <VARIANT>_<date>.tar.gz && bash build.sh
set -e
cd "$(dirname "$0")/.."
VARIANT=${1:-v1}
STATIONS=$(python3 -c "import sys; sys.path.insert(0, 'parsac'); import variants as V; print(' '.join(V.ALL_STATIONS))")
files=()
for st in $STATIONS; do
  for f in setups/$st/fabm_$VARIANT.yaml setups/$st/restart_$VARIANT.ncr setups/$st/gotm.yaml setups/$st/*.dat setups/$st/*.txt \
           setups/$st/temp_prof_* setups/$st/sal_prof_*; do
    if [ -f "$f" ]; then files+=("$f"); else echo "note: $f missing locally"; fi
  done
done
for f in parsac/*.py parsac/*.sh parsac/parameters_*.csv tools/*.py tools/*.sh; do [ -f "$f" ] && files+=("$f"); done
mkdir -p transfer
out=transfer/${VARIANT}_$(date +%Y%m%d_%H%M).tar.gz
tar -czf "$out" "${files[@]}"
tar -tzf "$out" > "${out%.tar.gz}.txt"
echo "$out: ${#files[@]} files, $(du -h "$out" | cut -f1) (list in ${out%.tar.gz}.txt)"
echo "on Scylla, at the repository root:  tar -xzvf $(basename "$out") && bash build.sh"
echo "  python parsac/calibrate.py --variant $VARIANT --test"
