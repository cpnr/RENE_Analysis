#!/bin/bash
# Detached TrigCounts chain: 3 runs in parallel, then summary + merged rate plot.
cd /home/ojk/analysis3
for r in 4238 4239 4240; do
  root -l -b -q "TrigCounts.C+($r)" > /home/ojk/analysis3/trigcounts_${r}_detached.log 2>&1 &
done
wait
echo "=== all TrigCounts done, BuildMonitorSummary ==="
root -l -b -q "BuildMonitorSummary.C+(4237,4240)"
echo "=== RateMonitor merged 4237-4240 ==="
root -l -b -q 'RateMonitor.C("4237,4238,4239,4240")'
echo "=== ALL DONE ==="
