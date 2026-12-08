# Regression checks

`root -l -b -q Checks/Regress.C` (about 30 s, one run of Step2 + the small pair files). Prints PASS/FAIL per item against
`Checks/Baseline.txt` (key, reference, tolerance); exits 1 on any FAIL. Run it after editing Step1/Step2/RunBothChannels or the
PSD macros. `NEW` lines are values without a baseline: add them to baseline.txt once they are trusted.
