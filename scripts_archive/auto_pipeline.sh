#!/bin/bash
# Sequential recovery pipeline for the IBD background runs.
#
# Why sequential: /scratch is NFS shared with live DAQ (run 4246) and the
# still-running 4240 PRD production, so we keep at most one heavy job of our
# own at a time here (the 4221 wide-cut pairing runs separately alongside).
#
# Chain:  4237 Step2 merge -> 4240 Step2 -> re-pair 4237 -> re-pair 4240
cd /home/ojk/analysis3

LOG=/tmp/auto_pipeline.log
say() { echo "[$(date '+%F %T')] $*" | tee -a "$LOG"; }

wait_for() {   # wait_for <pattern> <label>
    while pgrep -f "$1" > /dev/null; do sleep 30; done
    say "DONE: $2"
}

say "=== pipeline start ==="

# ---- 1) wait for the already-running 4237 Step2 merge ----
say "waiting for AnalysisStep2(4237) ..."
wait_for "AnalysisStep2.C\+\(4237" "AnalysisStep2(4237)"

n=$(root -l -b -q -e 'TFile *f=TFile::Open("/scratch/junkyo/SampleFiles/Step2/step2_Run004237_veto150.root");TTree*t=(TTree*)f->Get("T_Event");printf("NEV %lld\n",t?t->GetEntries():-1);' 2>/dev/null | grep '^NEV' | awk '{print $2}')
say "4237 merged T_Event entries = $n"

# ---- 2) 4240 Step2 (remaining subruns + merge) ----
say "starting AnalysisStep2(4240) ..."
root -l -b -q 'AnalysisStep2.C+(4240)' > /tmp/step2_4240.log 2>&1
say "DONE: AnalysisStep2(4240)  (parts: $(ls /scratch/junkyo/SampleFiles/Step2/parts/ | grep -c 'step2_Run004240_sub')/6024)"

# ---- 3) re-pair both runs on the now-complete Step2 ----
say "starting RunBothChannels(4237) ..."
root -l -b -q 'RunBothChannels.C+(4237)' > /tmp/pair4237_new.log 2>&1
say "DONE: RunBothChannels(4237)"

say "starting RunBothChannels(4240) ..."
root -l -b -q 'RunBothChannels.C+(4240)' > /tmp/pair4240_new.log 2>&1
say "DONE: RunBothChannels(4240)"

say "=== pipeline finished ==="
