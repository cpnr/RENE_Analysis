#!/bin/bash
# Catch up 4240 (Step1+Step2), then run pairing (RunBothChannels) for
# 4237, 4238, 4239, 4240 individually.
#
# 4240 is still being actively written by the DAQ (confirmed via mtime check
# at the time this was written), so as before we stop 2 subruns short of the
# newest PRD file to avoid reading a file mid-write.
cd /home/ojk/analysis3 || exit 1
exec > /home/ojk/analysis3/run_4237_4240_pairing.log 2>&1

echo "[$(date)] START"
df -h /scratch | tail -1

echo ""
echo "=============================================="
echo "[$(date)] Catch up 4240: Step1 + Step2"
echo "=============================================="
LAST=$(ls /scratch/RAW/004240/PRD/PRD_004240.*.root 2>/dev/null \
       | sed 's/.*\.\([0-9]*\)\.root/\1/' | sort -n | tail -1)
LAST=$((10#$LAST))
END=$((LAST - 2))
echo "[$(date)] newest PRD subrun = $LAST, processing up to $END"
if [ "$END" -ge 0 ]; then
    root -l -b -q "AnalysisStep1.C+(4240, 0, $END)" || { echo "ABORT: Step1 4240 failed"; exit 1; }
    root -l -b -q "AnalysisStep2.C(4240, 0, $END)"  || { echo "ABORT: Step2 4240 failed"; exit 1; }
else
    echo "[SKIP] not enough complete subruns yet."
fi

echo ""
echo "=============================================="
echo "[$(date)] Pairing (RunBothChannels) for 4237, 4238, 4239, 4240"
echo "=============================================="
for r in 4237 4238 4239 4240; do
    echo ""
    echo "---- Run $r ----"
    root -l -b -q "RunBothChannels.C($r)" || { echo "ABORT: RunBothChannels $r failed"; exit 1; }
done

echo ""
echo "[$(date)] ALL DONE"
df -h /scratch | tail -1
