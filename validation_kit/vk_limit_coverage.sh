#!/bin/bash
# Coverage of the 95% CL asymptotic (CLs) upper limit, blinded: toys from the default background model (each category at
# its fTest default function, sideband normalisations) with signal injected at R; the analysis model (envelope floating)
# gives an observed limit per toy; coverage = fraction of toys whose limit is above R (should be >= 0.95).
# usage: vk_limit_coverage.sh <full/<mass> dir> <R> <tag> <job index> [toys per job=25]
# optional: VK_TRUTH="name=value,..." overrides generation parameters (e.g. pdfindex_hgg_cat4Resolved_13TeV=4 and that
# category's sideband normalisation) to generate from another envelope member; the fit is unchanged.
D=$1; R=$2; TAG=$3; J=$4; NT=${5:-25}
cd $D; mkdir -p limcov/$TAG; cd limcov/$TAG
echo "$R $NT ${VK_TRUTH:-default}" > meta_$J.txt   # read by vk_limit_coverage_collect.py
S=$((700000 + $(echo -n "$TAG" | cksum | cut -d" " -f1) % 200000 + J * 101))
IDX=$(python3 -c "
import ROOT; ROOT.gErrorIgnoreLevel=ROOT.kFatal; ROOT.gSystem.Load('libHiggsAnalysisCombinedLimit')
F=ROOT.TFile.Open('../../ws.root'); w=F.Get('w')
print(','.join(f'{c.GetName()}={c.getIndex()}' for c in w.allCats() if c.GetName().startswith('pdfindex_')))")
FRZ=MH,$(echo $IDX | sed 's/=[0-9]*//g')
GENP=$(python3 -c "
import sys; d={}
for s in sys.argv[1:]:
    for kv in filter(None, s.split(',')): k, v = kv.split('='); d[k] = v
print(','.join(f'{k}={v}' for k, v in d.items()))" "$(cat ../../setp.txt)" "$IDX" "${VK_TRUTH:-}")
XR="--cminDefaultMinimizerStrategy 0 --X-rtd MINIMIZER_freezeDisassociatedParams --X-rtd MINIMIZER_multiMin_hideConstants --X-rtd MINIMIZER_multiMin_maskConstraints"
combine -M GenerateOnly -d ../../ws.root -m 125 -t $NT -s $S --saveToys --expectSignal $R --rMax 1000 \
  --setParameters $GENP --freezeParameters $FRZ -n _gen$J > gen_$J.log 2>&1
combine -M AsymptoticLimits -d ../../ws.root -m 125 -t $NT -s $S --toysFile higgsCombine_gen$J.GenerateOnly.mH125.$S.root \
  --run observed --rMax $(python3 -c "print(max(20, 20*$R))") --setParameters $(cat ../../setp.txt) --freezeParameters MH $XR -n _lim$J > lim_$J.log 2>&1
echo "$TAG $J $?"
