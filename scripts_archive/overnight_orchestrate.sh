#!/bin/bash
# Overnight sequential orchestrator (one heavy ROOT job at a time to respect
# shared-server load). Steps:
#   A. wait for the in-flight 4237 restore (PID passed as $1) to finish
#   B. restore 4221 to NORMAL physics window (Step3/4) + draw
#   C. hadd-merge BKG 4237 + 4238 Step3/Step4 trees -> pseudo-run 423738 + draw
# All output logged with timestamps.
set -u
cd /home/ojk/analysis3
LOG=/tmp/claude-1004/-home-ojk-analysis3/58651778-e621-4501-ae32-4630df923b6e/scratchpad/overnight.log
S3=/scratch/junkyo/SampleFiles/Step3
say(){ echo "[$(date '+%H:%M:%S')] $*" | tee -a "$LOG"; }

WAITPID="${1:-}"
if [ -n "$WAITPID" ]; then
  say "A. waiting for in-flight 4237 restore (PID $WAITPID)..."
  while kill -0 "$WAITPID" 2>/dev/null; do sleep 15; done
  say "A. 4237 restore process ended."
fi

# --- B. 4221 restore to normal window ---
say "B. 4221 RunBothChannels (normal window) start"
root -l -b -q 'RunBothChannels.C+(4221)' >> "$LOG" 2>&1
say "B. 4221 RunBoth done -> drawing"
root -l -b -q 'DrawBothChannels.C(4221)' >> "$LOG" 2>&1
cp results/IBD_Run004221_nGd.pdf results/IBD_Run004221_nGd_normal.pdf 2>/dev/null
cp results/IBD_Run004221_nH.pdf  results/IBD_Run004221_nH_normal.pdf  2>/dev/null
say "B. 4221 done (normal window plots saved)"

# --- C. merge BKG 4237 + 4238 -> pseudo run 423738 ---
say "C. hadd merge 4237+4238 -> 423738"
for tag in _nGd _nH; do
  for kind in step3 step4; do
    hadd -f "$S3/${kind}_Run423738${tag}.root" \
         "$S3/${kind}_Run004237${tag}.root" \
         "$S3/${kind}_Run004238${tag}.root" >> "$LOG" 2>&1
  done
done
say "C. merge done -> drawing merged BKG"
root -l -b -q 'DrawBothChannels.C(423738)' >> "$LOG" 2>&1
say "C. merged BKG (4237+4238) draw done -> IBD_Run423738_{nGd,nH}.pdf"

say "ALL DONE."
