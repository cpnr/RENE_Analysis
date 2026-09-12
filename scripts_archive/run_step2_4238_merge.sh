#!/bin/bash
cd /home/ojk/analysis3 || exit 1
while pgrep -f "DrawStep2_v6.C\+\(4221\)" > /dev/null; do sleep 10; done
exec > /home/ojk/analysis3/step2_4238_merge.log 2>&1
echo "[$(date)] START AnalysisStep2(4238) with auto-merge"
root -l -b -q "AnalysisStep2.C(4238)"
echo "[$(date)] DONE"
ls -la /scratch/junkyo/SampleFiles/Step2/step2_Run004238_veto150.root
