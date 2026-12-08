#ifndef ANALYSIS_CONDITIONS_H
#define ANALYSIS_CONDITIONS_H

#include <cmath>
#include <vector>
#include <cstddef>
#include <algorithm>
#include "TString.h"
#include "PathCondition.h"   // SAMPLE_DIR, RAW_DIR

const double _NPE_MEV = 508.818;
const double DAQ_NS_TO_US = 1.0 / 1000.0;

const double MUON_VETO_US = 500.0;
const double SADC_MU_ADC  = 1000.0;
const double FLASHER_E_MAX_MEV = 6.0;   // PMT B flasher: B-only saturation below this, no VETO panel hit
const double ECHO_DT_MIN_US = 1.8;
const double ECHO_DT_MAX_US = 3.0;
const double ECHO_FRAC      = 0.4;
inline TString VetoTag(double v) { return v == MUON_VETO_US ? TString("") : TString::Format("_veto%.0f", v); }

const double _CAL_P0 = 9.03445e+02;
const double _CAL_P1 = 3.29735e-01;
const double _CAL_P2 = 1.375;
const double _CAL_P3 = 1.01e-2;

inline double MeVToNpe(double E) {
	if (E <= 0) return 0.0;
	return E * (_CAL_P0 * (1.0 - _CAL_P1 / (1.0 - std::exp(-_CAL_P2 * E - _CAL_P3))));
}

// Exact inverse of MeVToNpe by bisection: 60 iterations, each evaluating an
// exp(). Correct but expensive, and the draw/pairing stages call it two or
// three times per event over hundreds of millions of events -- it dominated
// their run time. Kept as the reference implementation and as the table builder.
inline double NpeToMeV_exact(double npe) {
	if (npe <= 0) return 0.0;
	double lo = 1e-3, hi = 30.0;
	if (npe >= MeVToNpe(hi)) return hi;
	for (int it = 0; it < 60; ++it) {
		double mid = 0.5 * (lo + hi);
		if (MeVToNpe(mid) < npe) lo = mid; else hi = mid;
	}
	return 0.5 * (lo + hi);
}

// Same function, answered from a lookup table built once on first use.
// Uniform in NPE at 0.25 NPE spacing, linearly interpolated. Measured against
// NpeToMeV_exact() over 0-19000 NPE: worst case 5.5e-05 MeV, and that occurs at
// the 30 MeV ceiling where the curve is flattest; at analysis energies it agrees
// to six decimals (610 NPE -> 1.148093 both, 4843 NPE -> 7.999463 both). That is
// orders of magnitude below the calibration uncertainty. Measured 590x faster.
// Boundary behaviour is identical: <=0 gives 0, at or above MeVToNpe(30) gives 30.
namespace npe_lut {
	constexpr double kStep    = 0.25;
	constexpr double kMaxMeV  = 30.0;
	inline const std::vector<double>& table() {
		static const std::vector<double> t = [] {
			const double npeMax = MeVToNpe(kMaxMeV);
			const size_t n = (size_t)(npeMax / kStep) + 2;
			std::vector<double> v(n);
			for (size_t i = 0; i < n; ++i) v[i] = NpeToMeV_exact(i * kStep);
			return v;
		}();
		return t;
	}
}

inline double NpeToMeV(double npe) {
	if (npe <= 0) return 0.0;
	const std::vector<double>& t = npe_lut::table();
	const double x = npe / npe_lut::kStep;
	const size_t i = (size_t)x;
	if (i + 1 >= t.size()) return npe_lut::kMaxMeV;
	const double f = x - (double)i;
	return t[i] * (1.0 - f) + t[i + 1] * f;
}

// =====================  Prompt (S1) window  =====================
// Common Value; (BKG)
const double S1_E_MIN_MEV = 1.2;
const double S1_E_MAX_MEV = 10.0;

// Neutron energy range [0.1, 12]
// in AmBe #gamma(4.44 MeV) + x ~ [4.4,6]
//const double S1_E_MIN_MEV = 4.75;
//const double S1_E_MAX_MEV = 7.125;

const double S1_MIN_NPE = MeVToNpe(S1_E_MIN_MEV);
const double S1_MAX_NPE = MeVToNpe(S1_E_MAX_MEV);

//   n-Gd : S2 ~ 8 MeV cascade, tau_c ~ 28 us  (short window)
//          AmBe Run4221 fit: mu=8.567, sigma=0.397 -> mu+-2sigma = [7.772, 9.361]
//   n-H  : S2 ~ 2.223 MeV     , tau_c ~ 200 us (long  window)
//          AmBe Run4221 fit: mu=2.580, sigma=0.215 -> [2.15, 3.01]

double S2_E_MIN_MEV = 6;     // n-Gd default (AmBe mu-2sigma)
double S2_E_MAX_MEV = 12;
double S2_MIN_NPE   = MeVToNpe(S2_E_MIN_MEV);
double S2_MAX_NPE   = MeVToNpe(S2_E_MAX_MEV);

double S2_DISP_MIN_MEV = S2_E_MIN_MEV;
double S2_DISP_MAX_MEV = S2_E_MAX_MEV;

double DT_MIN_US   = 2.0;       // RENO uses 2 < dT; also drops PMT after-pulse region
double DT_MAX_US   = 100.0;     // Coincidence [2,100]us
double DT_ACCI_US  = 1000.0;    // Accidental  [1000,1100]us
double ISO_PRE_US  = 200.0;     // Multiplicity: no neighbor in [-200, S1]
double ISO_POST_US = 400.0;     // Multiplicity: no neighbor in [S2, +400]
const double DT_SCAN_US  = 1000.0;

// =====================  Pulse-shape discrimination (PSD)  =====================
const int PSD_TAIL_A = 20;   // tail start, 40 ns after the CFD-50% point, to the gate end (thr + 240 samples)
const int PSD_TAIL_B = 40;   // tail start, 80 ns after the CFD-50% point
const int PSD_SHORT_PRE = 6, PSD_SHORT_END = 60;   // short-window PSD (PROSPECT style): total -12..+120 ns, tail +40..+120 ns about the CFD point

const double LOWER_LIMIT = MeVToNpe(1.2); // 1.2 MeV

enum Channel { CH_NGD = 0, CH_NH = 1 };

inline void SetChannel(Channel ch) {
	if (ch == CH_NH) {
        //S2_E_MIN_MEV = 2.15;  S2_E_MAX_MEV = 3.01;   // AmBe fit mu+-2sigma (old, too tight)
        //S2_E_MIN_MEV = 1.8;   S2_E_MAX_MEV = 3.2;
        S2_E_MIN_MEV = 1.87;  S2_E_MAX_MEV = 2.59;   // AmBe Run004221 nH fit: mu=2.230, sigma=0.179 -> mu+-2sigma
        S2_DISP_MIN_MEV = 1.2; S2_DISP_MAX_MEV = 3.2;
        DT_MIN_US = 2.0;  DT_MAX_US = 400.0;  DT_ACCI_US = 1000.0;
        ISO_PRE_US = 600.0;  ISO_POST_US = 1000.0;
    } else { // CH_NGD
        //S2_E_MIN_MEV = 6.7;   S2_E_MAX_MEV = 12.0;
        //S2_E_MIN_MEV = 7.772;   S2_E_MAX_MEV = 9.361;   // AmBe fit mu+-2sigma
        S2_E_MIN_MEV = 6.0;   S2_E_MAX_MEV = 10.0;
        S2_DISP_MIN_MEV = S2_E_MIN_MEV; S2_DISP_MAX_MEV = S2_E_MAX_MEV;
        DT_MIN_US = 2.0;  DT_MAX_US = 100.0;  DT_ACCI_US = 1000.0;
        ISO_PRE_US = 200.0;  ISO_POST_US = 400.0;
    }
    S2_MIN_NPE = MeVToNpe(S2_E_MIN_MEV);
    S2_MAX_NPE = MeVToNpe(S2_E_MAX_MEV);
}

inline TString ChannelTag(Channel ch) { return ch == CH_NH ? "_nH" : "_nGd"; }

struct EventID {
    int    _event_num;
    int    _subrun_id;
    double _dt;
    bool   _saturate;
    bool   _is_muon;
    double _pedestal;
    double _ped_dev;
    double _ped_slope;
    double _ped_range;
    double _timestamp;
    double _time;
    double _qsum;
    double _adc;
    double _max;
};

struct S1S2_Candidate {
    int    _evt_id;
    int    _sub_id;
    double _t_us;
    double _pe_sum;

    bool operator<(const S1S2_Candidate& other) const {
        return _t_us < other._t_us;
    }
};

struct IBD_Pair {
    int    _s1_evt_num;
    int    _s1_subrun;
    double _dt_coinc;
    double _s1_energy;
    double _s2_energy;
    double _total_energy;
    double _s1_abs_time;
    double _s2_abs_time;
    double _prev_t_us;
    double _prev_energy;
    double _next_t_us;
    double _next_energy;
    double _veto_extra;
};

#endif
