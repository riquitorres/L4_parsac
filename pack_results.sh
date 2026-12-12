#!/bin/bash
files=()
echo "Packing results for variant=$1"
for variant in $1; do
    files+=( ./results/screen_${variant}/* ./results/calibrate*${variant}*.db ./results/screen_${variant}*.db ./results/calibrate_${variant}.config.json )
    files+=( ./results/analysis_${variant}  ./results/monitor_${variant} ./results/calibrate*${variant}*.npz )
done
tar -czf to_transfer.tar.gz "${files[@]}"
