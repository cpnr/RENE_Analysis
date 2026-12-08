#ifndef PATH_CONDITION_H
#define PATH_CONDITION_H

#ifndef SAMPLE_DIR
#define SAMPLE_DIR "Data/Sample/"   // analysis outputs (Step1..4)
#endif
#ifndef RAW_DIR
#define RAW_DIR    "Data/Raw/"      // raw PRD inputs
#endif
#ifndef RAW_DIR_ALT
#define RAW_DIR_ALT "Data/RawAlt/"
#endif
#ifndef RESULT_DIR
#define RESULT_DIR "results/"       // plot outputs
#endif

#include "TString.h"
#include "TSystem.h"
#include "TDatime.h"

// Date-stamped output directory, e.g. .../results/20260802/, created on
// demand. RESULT_DIR has to stay a plain macro because most macros build
// paths as  Form(RESULT_DIR "name_%s.pdf", ...)  -- a string-literal
// concatenation that a runtime value cannot take part in. New/updated code
// should use  ResultDir() + Form("name_%s.pdf", ...)  instead, so each day's
// plots land in their own directory rather than overwriting yesterday's.
inline TString RawRunDir(const char* run_str) {
	TString d = Form("%s%s", RAW_DIR, run_str);
	if (gSystem->AccessPathName(d)) {
		TString alt = Form("%s%s", RAW_DIR_ALT, run_str);
		if (!gSystem->AccessPathName(alt)) return alt;
	}
	return d;
}

inline TString ResultDir() {
	TDatime now;
	TString dir = Form("%s%d/", RESULT_DIR, now.GetDate());   // GetDate() = YYYYMMDD
	gSystem->mkdir(dir, kTRUE);
	return dir;
}

#endif
