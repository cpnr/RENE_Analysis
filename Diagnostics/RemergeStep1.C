// Re-run only the Step1 merge step for a run, rebuilding step1_Run<run>.root
// from the existing parts. No PRD reprocessing -- every part is already on
// disk and gets skipped, so this is seconds per run, not hours.
//
// Use it to pull newly-added T_State fields (n_events/n_veto/n_target/n_both)
// up into the merged T_LiveTime without touching the parts themselves.
//
// Usage:  root -l -b -q 'RemergeStep1.C+(4237)'
#include "../AnalysisStep1.C"

void RemergeStep1(int run) {
	// AnalysisStep1 skips any subrun whose part already exists and then always
	// re-merges over every part found, which is exactly the merge-only path.
	AnalysisStep1(run, 0, 60000, false);
}
