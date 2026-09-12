#!/bin/bash
# run_pipeline_small.sh
#   Standard pipeline for the small IBD runs discovered in the run catalog
#   that were missed by the earlier ">100 PRD files" filter (4293 has 91),
#   plus a handful of very short test/calibration-adjacent runs that still
#   have complete PRD (4276 and 4322 do NOT and are skipped).
#   Waits for pipeline_rest.sh (the 4288-4321 queue) to finish first.
cd /home/ojk/analysis3 || exit 1

echo "[$(date)] waiting for pipeline_rest.sh to finish ..."
while pgrep -f "run_pipeline_rest.sh" > /dev/null; do sleep 60; done
echo "[$(date)] previous pipeline done, starting small runs"

RUNS="4280 4282 4283 4284 4285 4286 4287 4293 4300 4301"

for r in $RUNS; do
    echo "===== [$(date)] Step1($r) ====="
    root -l -b -q "AnalysisStep1.C+($r)"   || { echo "FAIL Step1($r) -- skipping run"; continue; }
    echo "===== [$(date)] Step2($r) ====="
    root -l -b -q "AnalysisStep2.C+($r)"   || { echo "FAIL Step2($r) -- skipping run"; continue; }
    echo "===== [$(date)] RunBothChannels($r) ====="
    root -l -b -q "RunBothChannels.C+($r)" || { echo "FAIL RBC($r) -- skipping run"; continue; }
    echo "===== [$(date)] $r COMPLETE ====="
done

echo "PIPELINE_SMALL_DONE"
