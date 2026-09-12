#!/bin/bash
# Step1 + Step2 for runs 4239 and 4240.
#
# 4239: raw has 13,018 PRD files but Step1 only reached 8,374 subruns, so it is
#       ~4,600 subruns behind. Step1/Step2 are resumable, so this only
#       processes the new ones.
#
# 4240: still being written right now (merge_FADC_SADC is running and the
#       newest PRD file was touched minutes ago). Reading the file currently
#       being written gives a truncated tree, so the last two subruns are
#       deliberately left out and picked up on a later pass. The cutoff is
#       computed when this step actually starts, by which time more data will
#       have landed.
#
# Note: AnalysisStep1 is now PSD-aware, so subruns processed from here on get
# the qtA*/qtB*/pkOff* branches while older ones do not. That is harmless --
# nothing in the production pipeline reads them yet -- but any PSD study must
# restrict itself to the newer subrun range (PSDCheck takes subMin/subMax).
cd /home/ojk/analysis3 || exit 1
exec > /home/ojk/analysis3/run_4239_4240.log 2>&1

echo "[$(date)] START"
df -h /scratch | tail -1

echo ""
echo "=============================================="
echo "[$(date)] AnalysisStep1(4239)"
echo "=============================================="
root -l -b -q "AnalysisStep1.C+(4239)" || { echo "ABORT: Step1 4239 failed"; exit 1; }

echo ""
echo "=============================================="
echo "[$(date)] AnalysisStep2(4239)   [auto-merges at the end]"
echo "=============================================="
root -l -b -q "AnalysisStep2.C(4239)" || { echo "ABORT: Step2 4239 failed"; exit 1; }

# ---- 4240: stop short of the file still being written ----
LAST=$(ls /scratch/RAW/004240/PRD/PRD_004240.*.root 2>/dev/null \
       | sed 's/.*\.\([0-9]*\)\.root/\1/' | sort -n | tail -1)
LAST=$((10#$LAST))
END=$((LAST - 2))
echo ""
echo "=============================================="
echo "[$(date)] 4240: newest PRD subrun = $LAST, processing up to $END"
echo "=============================================="
if [ "$END" -lt 0 ]; then
    echo "[SKIP] not enough complete subruns for 4240 yet."
else
    root -l -b -q "AnalysisStep1.C+(4240, 0, $END)" || { echo "ABORT: Step1 4240 failed"; exit 1; }
    root -l -b -q "AnalysisStep2.C(4240, 0, $END)"  || { echo "ABORT: Step2 4240 failed"; exit 1; }
fi

echo ""
echo "[$(date)] ALL DONE"
df -h /scratch | tail -1
