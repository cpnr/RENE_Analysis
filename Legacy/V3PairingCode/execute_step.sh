#!/bin/bash

COLOR_GREEN="\033[1;32m"
COLOR_END="\033[0m"

run_file="../run.dat"
min_run=$1
max_run=$2

runs=($(awk '{print $1}' "$run_file"))

for run in "${runs[@]}"; do
if [[ "$run" =~ ^[0-9]+$ ]] && (( run >= ${min_run} && run <= ${max_run} )); then
echo -e "${COLOR_GREEN}Processing run $run.${COLOR_END}"

root -l -b -q "AnalysisStep1.C($run)"
root -l -b -q "AnalysisStep2.C($run)"
root -l -b -q "AnalysisStep3.C($run)"
root -l -b -q "AnalysisStep4.C($run)"


echo "Finished processing run $run."
fi
done
