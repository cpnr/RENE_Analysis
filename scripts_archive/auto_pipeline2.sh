#!/bin/bash
# Recovery pipeline for run 4240 after the corrupt-Step1-parts incident.
#
# Subruns 4389..6023 were written by a Step1 batch that produced unreadable
# baskets (83% corrupt in the scanned range); the source PRD files are intact,
# so those parts were deleted and are regenerated here from scratch.
#
# Kept strictly sequential: /scratch is NFS shared with the live DAQ (run 4246)
# and the still-running 4240 PRD production, so we take at most one heavy slot.
cd /home/ojk/analysis3

LOG=/tmp/auto_pipeline2.log
say() { echo "[$(date '+%F %T')] $*" | tee -a "$LOG"; }

say "=== pipeline2 start ==="

# ---- 1) regenerate Step1 parts 4389..6023 ----
say "AnalysisStep1(4240, 4389, 6023) ..."
root -l -b -q 'AnalysisStep1.C+(4240, 4389, 6023)' > /tmp/step1_4240_regen.log 2>&1
say "DONE Step1  (parts: $(ls /scratch/junkyo/SampleFiles/Step1/parts/ | grep -c 'step1_Run004240_sub')/6024)"

# ---- 2) Step2 (processes the newly regenerated subruns, then merges) ----
say "AnalysisStep2(4240) ..."
root -l -b -q 'AnalysisStep2.C+(4240)' > /tmp/step2_4240_regen.log 2>&1
say "DONE Step2  (parts: $(ls /scratch/junkyo/SampleFiles/Step2/parts/ | grep -c 'step2_Run004240_sub')/6024)"

# ---- 3) pairing on the now-complete Step2 ----
say "RunBothChannels(4240) ..."
root -l -b -q 'RunBothChannels.C+(4240)' > /tmp/pair4240_final.log 2>&1
say "DONE pairing"
grep -E "Step4 final" /tmp/pair4240_final.log | tee -a "$LOG"

say "=== pipeline2 finished ==="
