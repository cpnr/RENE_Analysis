#!/bin/bash
# run_pipeline_rest.sh
#   Standard pipeline (Step1 -> Step2 -> RunBothChannels) for the remaining
#   IBD runs (runtype.tsv: src=none) that already have PRD.
#   Waits for the 4240/4244/4245/4246 pipeline to finish first so the two
#   jobs don't compete for NFS bandwidth.
cd /home/ojk/analysis3 || exit 1

echo "[$(date)] waiting for pipeline_4240_4246 to finish ..."
while pgrep -f "run_pipeline_4240_4246.sh" > /dev/null; do sleep 60; done
echo "[$(date)] previous pipeline done, starting rest"

RUNS="4288 4289 4290 4291 4292 4294 4302 4303 4304 4305 4306 4307 4313 4314 4315 4316 4317 4318 4321"

for r in $RUNS; do
    echo "===== [$(date)] Step1($r) ====="
    root -l -b -q "AnalysisStep1.C+($r)"   || { echo "FAIL Step1($r) -- skipping run"; continue; }
    echo "===== [$(date)] Step2($r) ====="
    root -l -b -q "AnalysisStep2.C+($r)"   || { echo "FAIL Step2($r) -- skipping run"; continue; }
    echo "===== [$(date)] RunBothChannels($r) ====="
    root -l -b -q "RunBothChannels.C+($r)" || { echo "FAIL RBC($r) -- skipping run"; continue; }
    echo "===== [$(date)] $r COMPLETE ====="
done

echo "PIPELINE_REST_DONE"
