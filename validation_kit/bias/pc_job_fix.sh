#!/bin/bash
# HTCondor worker: one per-category bias-test job (patched combine). args: ID PREFIX
ID=$1; PREFIX=$2
source /cvmfs/cms.cern.ch/cmsset_default.sh; T=${VK_TARBALL:-/ceph/cms/store/user/mmasciov/bbgg_bias_review/cmssw_fix_slim.tgz}; if [ -r $T ]; then cp $T cmssw_fix.tgz; else xrdcp -s ${VK_TARBALL_XRD:-root://redirector.t2.ucsd.edu:1095//store/user/mmasciov/bbgg_bias_review/cmssw_fix_slim.tgz} cmssw_fix.tgz; fi; tar xzf cmssw_fix.tgz; tar xzf ws.tgz
ls -d CMSSW_*/ > /dev/null 2>&1 || { echo "[vk] no CMSSW tarball (VK_TARBALL=$VK_TARBALL): nothing run" >&2; exit 1; }
export SCRAM_ARCH=$(ls $(ls -d CMSSW_*/ | head -1)lib | head -1)   # el9_amd64_gcc13 for CMSSW_16_0_0
cd $(ls -d CMSSW_*/ | head -1)src && scramv1 b ProjectRename > /dev/null 2>&1; eval $(scramv1 runtime -sh); cd ../..
W=$PWD; LINE=$(sed -n "$((ID+1))p" pcjobs.txt)
LINE=${LINE//$PREFIX\/ws\//$W\/ws\/}
LINE=${LINE//$PREFIX\//$W\/out\/}
LINE=${LINE//-M GenerateOnly -d/-M GenerateOnly --rMax 100 -d}
export VK_JOBDIR=$W
bash -c "$LINE"
ec=0   # the job line always ends with "echo done": fail the job if combine crashed or a conversion found no fit
for f in $(find out -name "*.log"); do grep -q "segmentation violation\|There was a crash\|mdf_to_fitdiag: 0/" $f && { echo "[vk] failed: $f" >&2; ec=1; }; done
tar czf out_${ID}.tgz out
exit $ec
