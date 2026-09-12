#!/bin/bash
cd /home/ojk/analysis3 || exit 1
exec > /home/ojk/analysis3/gaincheck.log 2>&1
for r in 4221 4237 4238; do
  echo ""
  echo "=============================================="
  echo "[$(date)] GainRatioCheck($r)"
  echo "=============================================="
  root -l -b -q "GainRatioCheck.C+($r)"
done
echo ""
echo "[$(date)] ALL DONE"
