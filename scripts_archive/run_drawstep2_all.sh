#!/bin/bash
cd /home/ojk/analysis3 || exit 1
exec > /home/ojk/analysis3/drawstep2_all.log 2>&1

wait_for() { while pgrep -f "$1" > /dev/null; do sleep 10; done; }

echo "[$(date)] Waiting for current 4221 DrawStep2_v6 job..."
wait_for "DrawStep2_v6.C\+\(4221\)"
echo "[$(date)] 4221 done."

echo ""
echo "=============================================="
echo "[$(date)] DrawStep2_v6(4237)"
echo "=============================================="
root -l -b -q "DrawStep2_v6.C+(4237)"

echo ""
echo "=============================================="
echo "[$(date)] AnalysisStep2(4238) -- rebuild merged Step2 file"
echo "=============================================="
root -l -b -q "AnalysisStep2.C(4238)"

echo ""
echo "=============================================="
echo "[$(date)] DrawStep2_v6(4238)"
echo "=============================================="
root -l -b -q "DrawStep2_v6.C+(4238)"

echo ""
echo "[$(date)] ALL DONE (4221 already done earlier, 4237 + 4238 above)"
