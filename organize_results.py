#!/usr/bin/env python3
"""One-time reorg of results/ into topic subdirectories. Moves, never deletes."""
import re, shutil
from pathlib import Path

ROOT = Path("/home/ojk/analysis3/results")

# (destination subdir, regex on filename) -- first match wins, checked in order.
RULES = [
    ("calibration",        r"^(Energy_Calibration|Energy_Resolution|Compare_NPE|Compare_Resolution|AmBe4221_(WideVsNarrow|PeakModels|RealBkgSubtracted)|GainRatioCheck)"),
    ("na22_pulse_shape",   r"^PulseShape(Average|Compare)_Run003981"),
    ("ambe_4221_pairing",  r"(Run00422[14]|Run423738)"),
    ("ambe_4221_pairing",  r"^PulseShapeCompare_Run004221"),
    ("psd_check",          r"^PSDCheck_"),
    ("configuration",      r"_configuration\.pdf$"),
    ("ibd_background",     r"(Run0042(37|38|39|30|24|67)|RateMonitor|RateOverTime|AcciDt|AcciScan|AcciBumpCompare|MuonDtCheck|MuonRecoveryRate|SaturationCheck|SpecVsCut|PromptCutFlowFig|PairOrderDiag|FastNeutronCheck|DiagPrompt|AnalysisFlow_|DelayedPeakScan|MultiplicityDiag)"),
    ("misc",               r"^(Coincidence_Time|muondt_ngd|fastn_ngd|sat_4237|satch_4237|Step4_Final_Run004084|Step3_Result_MeV_NPE_Run004084|v2_AllOverlay_Run004084)"),
]

def classify(name):
    for dest, pattern in RULES:
        if re.search(pattern, name):
            return dest
    return "misc"

def main():
    moved, skipped = 0, 0
    files = [p for p in ROOT.rglob("*") if p.is_file()]
    for f in files:
        dest_sub = classify(f.name)
        dest_dir = ROOT / dest_sub
        dest_dir.mkdir(exist_ok=True)
        dest_path = dest_dir / f.name
        if dest_path == f:
            skipped += 1
            continue
        if dest_path.exists():
            # keep both: suffix with parent dirname to avoid collision
            dest_path = dest_dir / f"{f.parent.name}_{f.name}"
        shutil.move(str(f), str(dest_path))
        moved += 1
    # clean up now-empty date subdirs
    for d in ROOT.iterdir():
        if d.is_dir() and re.match(r"^\d{8}$", d.name):
            try:
                d.rmdir()
            except OSError:
                pass
    print(f"moved={moved} already_in_place={skipped}")
    for d in sorted(ROOT.iterdir()):
        if d.is_dir():
            n = len(list(d.glob("*")))
            print(f"  {d.name}/  ({n} files)")

if __name__ == "__main__":
    main()
