#!/bin/bash

COLOR_RED="\033[1;31m"
COLOR_END="\033[0m"

run_file="/home/ojk/analysis3/run.dat"

min_run=$1
max_run=$2

runs=($(awk '{print $1}' "$run_file"))

for run in "${runs[@]}"; do
    if [[ "$run" =~ ^[0-9]+$ ]] && (( run >= min_run && run <= max_run )); then
        echo -e "${COLOR_RED}Processing run $run.${COLOR_END}"

#	root -l -b -q "TimeVsRatio.C($run)"
#	root -l -b -q "TimeDifference.C($run)"
#	root -l -b -q "SeperateRatio.C($run)"
#	root -l -b -q "DrawStep2_v6.C($run)"
	#root -l -b -q "BkgSubtraction2.C($run, 3855)"
	root -l -b -q "BkgSubtraction2.C($run)"
#	root -l -b -q "CalibrationTime3.C($run)"

	echo -e "${COLOR_RED}Finished processing run $run \n${COLOR_END}"
fi
done

