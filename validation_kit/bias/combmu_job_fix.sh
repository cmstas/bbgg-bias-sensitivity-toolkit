#!/bin/bash
# HTCondor worker: combined-card mu-bias toys for one truth configuration and injection.
# args: ID J SEED NT ; needs cmssw.tgz, gen_comb.root, fit_comb.root, configs.txt
ID=$1; J=$2; SEED=$3; NT=$4
source /cvmfs/cms.cern.ch/cmsset_default.sh
T=${VK_TARBALL:-/ceph/cms/store/user/mmasciov/bbgg_bias_review/cmssw_fix_slim.tgz}; if [ -r $T ]; then cp $T cmssw_fix.tgz; else xrdcp -s ${VK_TARBALL_XRD:-root://redirector.t2.ucsd.edu:1095//store/user/mmasciov/bbgg_bias_review/cmssw_fix_slim.tgz} cmssw_fix.tgz; fi; tar xzf cmssw_fix.tgz
ls -d CMSSW_*/ > /dev/null 2>&1 || { echo "[vk] no CMSSW tarball (VK_TARBALL=$VK_TARBALL): nothing run" >&2; exit 1; }
export SCRAM_ARCH=$(ls $(ls -d CMSSW_*/ | head -1)lib | head -1)   # el9_amd64_gcc13 for CMSSW_16_0_0
cd $(ls -d CMSSW_*/ | head -1)src && scramv1 b ProjectRename > /dev/null 2>&1; eval $(scramv1 runtime -sh); cd ../..
IFS='|' read -r _ RINJ LO HI SET FRZ PIDX <<< "$(grep "^${ID}|" configs.txt)"
XRTD="--X-rtd MINIMIZER_freezeDisassociatedParams --X-rtd MINIMIZER_multiMin_hideConstants --X-rtd MINIMIZER_multiMin_maskConstraints"
# MultiDimFit singles: same best fit as FitDiagnostics, ~5x faster; FitDiagnostics segfaults with freezeDisassociatedParams + RooMultiPdf
FIT="-M MultiDimFit --algo singles -d fit_comb.root -m 125 -t $NT -s $SEED --toysFile higgsCombine_gen.GenerateOnly.mH125.${SEED}.root --cminDefaultMinimizerStrategy 0 --robustFit 1 --rMin $LO --rMax $HI $XRTD"
combine -M GenerateOnly -d gen_comb.root -m 125 --rMax 100 --setParameters MH=125,$SET --freezeParameters MH,$FRZ --expectSignal $RINJ -t $NT -s $SEED --saveToys -n _gen > gen.log 2>&1
combine $FIT --setParameters MH=125 --freezeParameters MH -n _env > env.log 2>&1
combine $FIT --setParameters MH=125,$PIDX --freezeParameters MH,$FRZ -n _same > same.log 2>&1
mv higgsCombine_env.MultiDimFit.mH125.${SEED}.root res_${ID}_${J}_env.root 2>/dev/null || touch res_${ID}_${J}_env.root
mv higgsCombine_same.MultiDimFit.mH125.${SEED}.root res_${ID}_${J}_same.root 2>/dev/null || touch res_${ID}_${J}_same.root
tail -n 3 gen.log env.log same.log
