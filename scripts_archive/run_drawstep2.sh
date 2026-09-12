#!/bin/bash
cd /home/ojk/analysis3 || exit 1
exec > /home/ojk/analysis3/drawstep2.log 2>&1
for r in 4231 4237; do
  echo "=============================================="
  echo "[$(date)] DrawStep2_v6($r)"
  echo "=============================================="
  root -l -b -q "DrawStep2_v6.C+($r)"
done
echo "[$(date)] ALL DONE"
