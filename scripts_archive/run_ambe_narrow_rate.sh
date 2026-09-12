#!/bin/bash
# Runs AFTER the whole 4237 queue (narrow/broad + PromptCutFlowFig) finishes.
# Self-contained: sets narrow AmBe S1 window itself, runs AccidentalRateBoth
# on 4221 to empirically check whether R_prompt still matches between n-Gd/n-H
# when S1 is restricted to the AmBe peak, then restores the normal broad
# window (the pipeline's default operating state) at the end.
set -u
cd /home/ojk/analysis3
PROMPT_LOG=/tmp/claude-1004/-home-ojk-analysis3/58651778-e621-4501-ae32-4630df923b6e/scratchpad/promptcutflow_last.log
LOG=/tmp/claude-1004/-home-ojk-analysis3/58651778-e621-4501-ae32-4630df923b6e/scratchpad/ambe_narrow_rate.log
say(){ echo "[$(date '+%H:%M:%S')] $*" | tee -a "$LOG"; }

say "waiting for the 4237 queue (PromptCutFlowFig) to fully finish..."
until grep -q "PromptCutFlowFig(4237) DONE" "$PROMPT_LOG" 2>/dev/null; do sleep 20; done
say "4237 queue finished. Switching header to narrow AmBe S1 window."

python3 - <<'PYEOF'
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

rm -f AccidentalRateBoth_C.so AccidentalRateBoth_C.d AccidentalRateBoth_C_ACLiC_dict_rdict.pcm

say "AccidentalRateBoth(4221) narrow window start"
root -l -b -q 'AccidentalRateBoth.C+(4221)' >> "$LOG" 2>&1
say "AccidentalRateBoth(4221) narrow window DONE"

say "restoring header to normal broad window (1.2-12), pipeline default"
python3 - <<'PYEOF'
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
rm -f AccidentalRateBoth_C.so AccidentalRateBoth_C.d AccidentalRateBoth_C_ACLiC_dict_rdict.pcm RunBothChannels_C.so RunBothChannels_C.d RunBothChannels_C_ACLiC_dict_rdict.pcm

say "ALL DONE (AmBe narrow-window rate check)."
