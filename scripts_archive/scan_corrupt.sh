#!/bin/bash
# Scan Step1 parts for corrupt baskets.
#
# A corrupt basket can Fatal-abort the ROOT process, so each file is checked in
# its OWN short-lived process: an abort then only costs that one file and the
# loop keeps going. Prints one subrun id per line for every bad file.
#
# Usage: ./scan_corrupt.sh <run> <firstSubrun> <lastSubrun>
RUN=$1; FIRST=$2; LAST=$3
D=/scratch/junkyo/SampleFiles/Step1/parts

for ((s=FIRST; s<=LAST; s++)); do
    f=$(printf "%s/step1_Run%06d_sub%05d.root" "$D" "$RUN" "$s")
    [ -f "$f" ] || { echo "MISSING $s"; continue; }
    out=$(timeout 120 root -l -b -q -e "
        TFile *f=TFile::Open(\"$f\");
        if(!f||f->IsZombie()){printf(\"BAD\\n\");gSystem->Exit(1);}
        TTree*t=(TTree*)f->Get(\"T_Event\");
        if(!t){printf(\"BAD\\n\");gSystem->Exit(1);}
        Long64_t n=t->GetEntries();
        // touch first/middle/last entry: corruption seen so far is in basket 0,
        // but sample the whole file so a late bad basket is caught too
        Long64_t idx[3]={0,n/2,n-1};
        for(int i=0;i<3;i++){ if(t->GetEntry(idx[i])<=0){printf(\"BAD\\n\");gSystem->Exit(1);} }
        printf(\"OK %lld\\n\", n);
    " 2>&1)
    rc=$?
    # NB: `root -q -e` exits non-zero even on success here, so judge by output,
    # not by exit code -- except for a timeout (124), which is its own failure.
    if [ $rc -eq 124 ] || ! echo "$out" | grep -q "^OK " \
       || echo "$out" | grep -qE "BAD|error -[0-9] in inflate|Fatal|zombie"; then
        echo "CORRUPT $s"
    fi
done
