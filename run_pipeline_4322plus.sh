#!/bin/bash
# run_pipeline_4322plus.sh
#   Standard pipeline for the IBD runs that appeared in the catalog after the
#   4237-4321 batch was done and now have complete PRD.
cd /home/ojk/analysis3 || exit 1

RUNS="4322 4323 4329 4330 4331 4332 4333 4334"

for r in $RUNS; do
    echo "===== [$(date)] Step1($r) ====="
    root -l -b -q "AnalysisStep1.C+($r)"   || { echo "FAIL Step1($r) -- skipping run"; continue; }
    echo "===== [$(date)] Step2($r) ====="
    root -l -b -q "AnalysisStep2.C+($r)"   || { echo "FAIL Step2($r) -- skipping run"; continue; }
    echo "===== [$(date)] RunBothChannels($r) ====="
    root -l -b -q "RunBothChannels.C+($r)" || { echo "FAIL RBC($r) -- skipping run"; continue; }
    echo "===== [$(date)] $r COMPLETE ====="
done

echo "PIPELINE_4322PLUS_DONE"
