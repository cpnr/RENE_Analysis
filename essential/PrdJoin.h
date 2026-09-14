#ifndef PRD_JOIN_H
#define PRD_JOIN_H

#include "TFile.h"
#include "TTree.h"
#include <vector>
#include <cmath>
#include <cstdio>

// Join a Step1 part to its PRD file by TRIGGER TIME, not by entry index.
//
// Entry index is not a safe key: for run 4237 the PRD files from subrun ~4000
// on no longer hold the same events Step1 processed (counts differ in BOTH
// directions, +1220 here, -559 there), almost certainly because the PRD was
// re-synced from KHU after Step1 ran -- and `rsync -a` preserves mtime, so the
// file dates do not reveal it. Joining by index there silently pairs each
// Step1 event with somebody else's EventType.
//
// Time is a safe key. Step1 stores _timestamp = TCBTRGTime + a carry that is
// constant within a subrun except where the TCB counter wraps, and Step1's wrap
// rule is reproducible here. So: rebuild a monotonic PRD time with the same
// rule, rebase both streams to their own first entry, and two-pointer merge
// them with a tolerance. Entries present in only one stream are dropped rather
// than mispaired, and the caller is told how many matched.

struct PrdMatch {
    std::vector<Long64_t> i1;   // Step1 entry
    std::vector<Long64_t> ip;   // matching PRD entry
    Long64_t n1 = 0, np = 0;    // stream lengths
};

// tolNs: how close two trigger times must be to be the same trigger. The TCB
// clock is common to both records, so a true pair agrees exactly; the tolerance
// only absorbs float rounding in the stored double.
inline PrdMatch JoinStep1ToPrd(TTree* t1, double* step1Time, Long64_t n1,
                               TTree* tp, double* prdTcb, Long64_t np,
                               double tolNs = 50.0) {
    PrdMatch m; m.n1 = n1; m.np = np;
    if (n1 == 0 || np == 0) return m;

    // monotonic PRD time, same wrap rule as AnalysisStep1's TimeCarry
    std::vector<double> pt(np);
    {
        double offset = 0, prev = 0;
        for (Long64_t i = 0; i < np; ++i) {
            tp->GetEntry(i);
            double raw = *prdTcb;
            if (i > 0 && raw < prev) offset += prev;
            prev = raw;
            pt[i] = raw + offset;
        }
        double base = pt[0];
        for (auto& v : pt) v -= base;
    }
    // Step1 time is already monotonic across the whole run; rebase per subrun
    std::vector<double> st(n1);
    {
        for (Long64_t i = 0; i < n1; ++i) { t1->GetEntry(i); st[i] = *step1Time; }
        double base = st[0];
        for (auto& v : st) v -= base;
    }

    m.i1.reserve(std::min(n1, np)); m.ip.reserve(std::min(n1, np));
    Long64_t a = 0, b = 0;
    while (a < n1 && b < np) {
        double d = st[a] - pt[b];
        if (std::fabs(d) <= tolNs) { m.i1.push_back(a); m.ip.push_back(b); ++a; ++b; }
        else if (d > 0) ++b;      // PRD is behind -> it has an event Step1 lacks
        else             ++a;     // Step1 is behind
    }
    return m;
}

inline void ReportJoin(const char* what, const PrdMatch& m) {
    double f = m.n1 ? 100.0 * m.i1.size() / m.n1 : 0;
    printf("  [join] %s  step1=%lld prd=%lld matched=%zu (%.1f%% of step1)\n",
           what, m.n1, m.np, m.i1.size(), f);
}

#endif
