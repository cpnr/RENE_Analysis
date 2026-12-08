// Usage:   root -l -b -q 'DrawBothChannels.C(4221)'

#include "IBD/DrawIBD.C"

void DrawBothChannels(int run, double veto_cut_us = MUON_VETO_US) {
	const char* tags[2] = { "_nGd", "_nH" };
	for (const char* t : tags) {
		printf("\n#####################################################\n");
		printf("#  Drawing channel %s  (Run %06d)\n", t, run);
		printf("#####################################################\n");
		DrawIBD(run, t, veto_cut_us);
	}
	printf("\n[DONE] Drew both channels -> IBD_Run%06d_nGd.pdf , _nH.pdf\n", run);
}

void DrawBothChannels(TString runTag, double veto_cut_us = MUON_VETO_US) {
	const char* tags[2] = { "_nGd", "_nH" };
	for (const char* t : tags) {
		printf("\n#####################################################\n");
		printf("#  Drawing channel %s  (Run %s)\n", t, runTag.Data());
		printf("#####################################################\n");
		DrawIBD(runTag, t, veto_cut_us);
	}
	printf("\n[DONE] Drew both channels -> IBD_Run%s_nGd.pdf , _nH.pdf\n", runTag.Data());
}
