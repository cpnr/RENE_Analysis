#!/bin/bash
# Runs PromptCutFlowFig(4237) LAST, only after run_4237_narrow.sh's whole
# broad/narrow sequence has fully completed (its own log ends with ALL DONE).
set -u
cd /home/ojk/analysis3
NARROW_LOG=/tmp/claude-1004/-home-ojk-analysis3/58651778-e621-4501-ae32-4630df923b6e/scratchpad/run_4237_narrow.log
LOG=/tmp/claude-1004/-home-ojk-analysis3/58651778-e621-4501-ae32-4630df923b6e/scratchpad/promptcutflow_last.log
say(){ echo "[$(date '+%H:%M:%S')] $*" | tee -a "$LOG"; }

say "waiting for run_4237_narrow.sh to fully finish (ALL DONE)..."
until grep -q "ALL DONE" "$NARROW_LOG" 2>/dev/null; do sleep 20; done
say "narrow/broad sequence finished. Starting PromptCutFlowFig(4237) now."

rm -f PromptCutFlowFig_C.so PromptCutFlowFig_C.d PromptCutFlowFig_C_ACLiC_dict_rdict.pcm
root -l -b -q 'PromptCutFlowFig.C+(4237, CH_NGD)' >> "$LOG" 2>&1
say "PromptCutFlowFig(4237) DONE."
