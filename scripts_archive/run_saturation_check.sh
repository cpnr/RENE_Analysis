#!/bin/bash
cd /home/ojk/analysis3 || exit 1
exec > /home/ojk/analysis3/saturation_check.log 2>&1

wait_for() { while pgrep -f "$1" > /dev/null; do sleep 10; done; }

echo "[$(date)] Waiting for DrawStep2 queue to finish..."
wait_for "DrawStep2_v6.C\+\(4221\)"
wait_for "AnalysisStep2.C\(4238\)"
wait_for "DrawStep2.C\+"

echo ""
echo "=============================================="
echo "[$(date)] SaturationCheck(4237)"
echo "=============================================="
root -l -b -q "SaturationCheck.C+(4237)"

echo ""
echo "=============================================="
echo "[$(date)] SaturationChannelCheck(4237)"
echo "=============================================="
root -l -b -q "SaturationChannelCheck.C+(4237)"

echo ""
echo "[$(date)] ALL DONE"
