#!/bin/bash
# PSD feasibility test on a SMALL slice of the Cf252 run.
#
# Cf252 emits fission neutrons and gammas together, so both populations are in
# one dataset -- if the LS has any pulse-shape separation, two bands appear.
# Only subruns 0-19 are reprocessed: the point is to answer "does PSD work at
# all" before paying for a full-run Step1 pass.
#
# AnalysisStep1 is resumable and SKIPS subruns whose part file already exists,
# so the pre-PSD parts for these subruns were moved to
# Step1/parts/backup_prePSD_4231/ first. They can be restored from there if
# the PSD version needs to be rolled back.
cd /home/ojk/analysis3 || exit 1
exec > /home/ojk/analysis3/psd_test.log 2>&1

wait_for() { while pgrep -f "$1" > /dev/null; do sleep 20; done; }

echo "[$(date)] waiting for running jobs (avoid disk I/O contention)..."
wait_for "DelayedPeakScan.C"
wait_for "AnalysisFlowFig.C"
wait_for "RunBothChannels.C"
echo "[$(date)] clear."

echo ""
echo "=============================================="
echo "[$(date)] AnalysisStep1(4231, subrun 0-19)  [PSD-aware, CFD-aligned]"
echo "=============================================="
root -l -b -q "AnalysisStep1.C+(4231, 0, 19)" || { echo "ABORT: Step1 failed"; exit 1; }

echo ""
echo "=============================================="
echo "[$(date)] PSDCheck(4231)  -- tail A (40 ns) and B (80 ns)"
echo "=============================================="
root -l -b -q "PSDCheck.C+(4231, 0)"
root -l -b -q "PSDCheck.C+(4231, 1)"

echo ""
echo "[$(date)] ALL DONE"
