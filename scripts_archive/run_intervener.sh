#!/bin/bash
cd /home/ojk/analysis3 || exit 1
exec > /home/ojk/analysis3/intervener.log 2>&1
# 4237/4238 have parts -> sample 1-in-10. 4221 has only the merged file, so
# the stride is ignored there (handled inside the macro).
for spec in "4237 0" "4237 1" "4221 0" "4221 1"; do
  set -- $spec
  r=$1; ch=$2
  echo ""
  echo "=============================================="
  echo "[$(date)] IntervenerCheck($r, channel=$ch)"
  echo "=============================================="
  root -l -b -q "IntervenerCheck.C+($r, $ch, 150.0, 10)"
done
echo ""
echo "[$(date)] ALL DONE"
