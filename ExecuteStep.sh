#!/bin/bash

COLOR_RED="\033[1;31m"
COLOR_END="\033[0m"

cd "$(dirname "$0")" || exit 1
run_file="RunList.dat"

min_run=$1
max_run=$2

runs=($(awk '{print $1}' "$run_file"))

for run in "${runs[@]}"; do
    if [[ "$run" =~ ^[0-9]+$ ]] && (( run >= min_run && run <= max_run )); then
        echo -e "${COLOR_RED}Processing run $run.${COLOR_END}"

	root -l -b -q "AnalysisStep1.C($run)"
	root -l -b -q "AnalysisStep2.C($run)"
	root -l -b -q "RunBothChannels.C($run)"

	echo -e "${COLOR_RED}Finished processing run $run \n${COLOR_END}"
fi
done

