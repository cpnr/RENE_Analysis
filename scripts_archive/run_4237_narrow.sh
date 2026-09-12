#!/bin/bash
# Queue: wait for PromptCutFlowFig(4237) to finish, then do the same
# broad/narrow AmBe-window comparison for 4237 that was done for 4221.
set -u
cd /home/ojk/analysis3
LOG=/tmp/claude-1004/-home-ojk-analysis3/58651778-e621-4501-ae32-4630df923b6e/scratchpad/run_4237_narrow.log
say(){ echo "[$(date '+%H:%M:%S')] $*" | tee -a "$LOG"; }

say "waiting for PromptCutFlowFig(4237) to finish..."
while pgrep -f "PromptCutFlowFig.C+(4237" > /dev/null; do sleep 15; done
say "PromptCutFlowFig(4237) done."

say "switching header to narrow AmBe S1 window (4.75-7.125)"
python3 - <<'PYEOF'
import re
p = "essential/AnalysisCondition.h"
s = open(p).read()
s = s.replace(
"const double S1_E_MIN_MEV = 1.2;\nconst double S1_E_MAX_MEV = 12.0;",
"//const double S1_E_MIN_MEV = 1.2;\n//const double S1_E_MAX_MEV = 12.0;")
s = s.replace(
"//const double S1_E_MIN_MEV = 4.75;\n//const double S1_E_MAX_MEV = 7.125;",
"const double S1_E_MIN_MEV = 4.75;\nconst double S1_E_MAX_MEV = 7.125;")
open(p, "w").write(s)
PYEOF
grep "^const double S1_E_M\|^//const double S1_E_M" essential/AnalysisCondition.h | tee -a "$LOG"

rm -f RunBothChannels_C.so RunBothChannels_C.d RunBothChannels_C_ACLiC_dict_rdict.pcm DrawIBD_C.so DrawIBD_C.d DrawIBD_C_ACLiC_dict_rdict.pcm

say "RunBothChannels(4237) narrow window start"
root -l -b -q 'RunBothChannels.C+(4237)' >> "$LOG" 2>&1
say "RunBothChannels(4237) narrow done -> drawing"
root -l -b -q 'DrawBothChannels.C(4237)' >> "$LOG" 2>&1
cp results/IBD_Run004237_nGd.pdf results/IBD_Run004237_nGd_narrow.pdf
cp results/IBD_Run004237_nH.pdf  results/IBD_Run004237_nH_narrow.pdf
say "narrow backup saved -> IBD_Run004237_{nGd,nH}_narrow.pdf"

say "restoring header to normal broad window (1.2-12)"
python3 - <<'PYEOF'
import re
p = "essential/AnalysisCondition.h"
s = open(p).read()
s = s.replace(
"const double S1_E_MIN_MEV = 4.75;\nconst double S1_E_MAX_MEV = 7.125;",
"//const double S1_E_MIN_MEV = 4.75;\n//const double S1_E_MAX_MEV = 7.125;")
s = s.replace(
"//const double S1_E_MIN_MEV = 1.2;\n//const double S1_E_MAX_MEV = 12.0;",
"const double S1_E_MIN_MEV = 1.2;\nconst double S1_E_MAX_MEV = 12.0;")
open(p, "w").write(s)
PYEOF
grep "^const double S1_E_M\|^//const double S1_E_M" essential/AnalysisCondition.h | tee -a "$LOG"

rm -f RunBothChannels_C.so RunBothChannels_C.d RunBothChannels_C_ACLiC_dict_rdict.pcm DrawIBD_C.so DrawIBD_C.d DrawIBD_C_ACLiC_dict_rdict.pcm

say "RunBothChannels(4237) restore to broad start"
root -l -b -q 'RunBothChannels.C+(4237)' >> "$LOG" 2>&1
say "RunBothChannels(4237) broad restore done -> drawing"
root -l -b -q 'DrawBothChannels.C(4237)' >> "$LOG" 2>&1
cp results/IBD_Run004237_nGd.pdf results/IBD_Run004237_nGd_broad.pdf
cp results/IBD_Run004237_nH.pdf  results/IBD_Run004237_nH_broad.pdf
say "broad restore confirmed -> IBD_Run004237_{nGd,nH}_broad.pdf"

say "ALL DONE (4237 broad/narrow)."
