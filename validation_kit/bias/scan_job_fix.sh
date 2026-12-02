#!/bin/bash
# HTCondor worker for the asymptotic-validity scan.
#   hn  R J SEED : HybridNew LHC-limits toys at r = R (1000 s+b + 1000 b), blind (background-only Asimov as data)
#   sig J SEED   : 500 background-only toys, each fitted with -M Significance (analysis model)
MODE=$1; shift
source /cvmfs/cms.cern.ch/cmsset_default.sh
T=${VK_TARBALL:-/ceph/cms/store/user/mmasciov/bbgg_bias_review/cmssw_fix_slim.tgz}; if [ -r $T ]; then cp $T cmssw_fix.tgz; else xrdcp -s ${VK_TARBALL_XRD:-root://redirector.t2.ucsd.edu:1095//store/user/mmasciov/bbgg_bias_review/cmssw_fix_slim.tgz} cmssw_fix.tgz; fi; tar xzf cmssw_fix.tgz
ls -d CMSSW_*/ > /dev/null 2>&1 || { echo "[vk] no CMSSW tarball (VK_TARBALL=$VK_TARBALL): nothing run" >&2; exit 1; }
export SCRAM_ARCH=$(ls $(ls -d CMSSW_*/ | head -1)lib | head -1)   # el9_amd64_gcc13 for CMSSW_16_0_0
cd $(ls -d CMSSW_*/ | head -1)src && scramv1 b ProjectRename > /dev/null 2>&1; eval $(scramv1 runtime -sh); cd ../..
SETP=$(cat setp.txt); RMAX=$(cat rmax.txt)
XR="--cminDefaultMinimizerStrategy 0 --X-rtd MINIMIZER_freezeDisassociatedParams --X-rtd MINIMIZER_multiMin_hideConstants --X-rtd MINIMIZER_multiMin_maskConstraints"
if [ "$MODE" = hn ]; then
  R=$1; J=$2; SEED=$3
  combine -M HybridNew -d ws.root -m 125 -t -1 --expectSignal 0 --LHCmode LHC-limits --singlePoint $R -T 1000 --clsAcc 0 --fullBToys \
    -s $SEED --saveHybridResult --setParameters $SETP --freezeParameters MH --rMax $RMAX $XR -n _pt${R}_${J} > hn.log 2>&1
  mv higgsCombine_pt${R}_${J}.HybridNew.mH125.${SEED}.root out_hn_${R}_${J}.root 2>/dev/null || touch out_hn_${R}_${J}.root
else
  J=$1; SEED=$2
  combine -M GenerateOnly -d ws.root -m 125 --setParameters $SETP --freezeParameters MH,rgx{pdfindex_.*} --expectSignal 0 --rMax $RMAX -t 500 -s $SEED --saveToys -n _gen > gen.log 2>&1
  combine -M Significance -d ws.root -m 125 -t 500 -s $SEED --toysFile higgsCombine_gen.GenerateOnly.mH125.${SEED}.root \
    --setParameters MH=125 --freezeParameters MH --rMax $RMAX $XR -n _sig > sig.log 2>&1
  mv higgsCombine_sig.Significance.mH125.${SEED}.root out_sig_${J}.root 2>/dev/null || touch out_sig_${J}.root
fi
tail -n 3 *.log
