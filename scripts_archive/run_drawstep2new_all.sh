#!/bin/bash
cd /home/ojk/analysis3 || exit 1
exec > /home/ojk/analysis3/drawstep2new_all.log 2>&1

wait_for() { while pgrep -f "$1" > /dev/null; do sleep 10; done; }

echo "[$(date)] Waiting for the old DrawStep2_v6(4221) job to finish..."
wait_for "DrawStep2_v6.C\+\(4221\)"
echo "[$(date)] done."

echo ""
echo "=============================================="
echo "[$(date)] AnalysisStep2(4238) -- rebuild merged Step2 file (auto-hadd)"
echo "=============================================="
root -l -b -q "AnalysisStep2.C(4238)"

for r in 4221 4237 4238; do
  echo ""
  echo "=============================================="
  echo "[$(date)] DrawStep2($r)"
  echo "=============================================="
  root -l -b -q "DrawStep2.C+($r)"
done

echo ""
echo "[$(date)] ALL DONE"
