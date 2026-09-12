#!/bin/bash
cd /home/ojk/analysis3 || exit 1
# wait for the 4237 job (started by run_drawstep2.sh) to finish first
while pgrep -f "DrawStep2_v6.C\+\(4237\)" > /dev/null; do sleep 10; done
exec >> /home/ojk/analysis3/drawstep2.log 2>&1
echo ""
echo "=============================================="
echo "[$(date)] DrawStep2_v6(4221)"
echo "=============================================="
root -l -b -q "DrawStep2_v6.C+(4221)"
echo "[$(date)] ALL DONE (4221)"
