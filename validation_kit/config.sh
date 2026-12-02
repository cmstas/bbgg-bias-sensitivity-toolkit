# validation_kit configuration. Edit, then run  ./vk_run.sh <stage> [mass]  (vk_run.sh sources this file; set VK_CONFIG to use another).
# Values already set in the environment win, so  VK_WORK=/some/dir ./vk_run.sh ...  works.
export VK_KIT=${VK_KIT:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}
export VK_FF_ORIG=${VK_FF_ORIG:-/home/users/jachisma/HH/finalfits/CMSSW_14_1_0_pre4/src/flashggFinalFit}   # production flashggFinalFit: Background/, Combine/Datacard_2016-2025_cats_<TAG>, Combine/Models_<TAG>
# Cards used by every stage after "envelopes": the fixed-fTest area if it exists (set VK_USE_ORIGINAL_ENVELOPES=yes to force the production cards)
if [ -d "${VK_WORK:-$HOME/bbgg_validation_final}/fixed_envelopes/Combine" ] && [ "$VK_USE_ORIGINAL_ENVELOPES" != yes ]; then export VK_FF=${VK_WORK:-$HOME/bbgg_validation_final}/fixed_envelopes; else export VK_FF=$VK_FF_ORIG; fi
export VK_WORK=${VK_WORK:-$HOME/bbgg_validation_final}                                             # all outputs go here
export VK_CMSSW=${VK_CMSSW:-/home/users/mmasciov/bbgg_bias_review/cmsfix11/CMSSW_16_0_0}   # combine v11.1.0 + the RooDoubleCBFast fix (stage "check" verifies it); combineTool.py and plotImpacts.py come with it
export VK_FTEST_CMSSW=${VK_FTEST_CMSSW:-/home/users/jachisma/HH/finalfits/CMSSW_14_1_0_pre4}   # CMSSW of the production flashggFinalFit: stage "envelopes" rebuilds fTest there
export VK_ENV=${VK_ENV:-$VK_KIT/env_cmssw.sh}       # sources the environment of VK_CMSSW (or set your own script)
export VK_TARBALL=${VK_TARBALL:-/ceph/cms/store/user/$USER/bbgg_validation/cmssw_v11fix_slim.tgz}       # CMSSW tarball for condor (stage "tarball" makes it)
export VK_TARBALL_XRD=${VK_TARBALL_XRD:-root://redirector.t2.ucsd.edu:1095//store/user/$USER/bbgg_validation/cmssw_v11fix_slim.tgz}
export X509_USER_PROXY=${X509_USER_PROXY:-/tmp/x509up_u$(id -u)}
# Mass points: NAME | card tags of the full (boosted + resolved) card | card tags whose categories get the per-category tests
MASSES=(
  "M400|M400_v8|M400_v8"
  "M900|M900_v4,M900_boosted_v2|M900_v4,M900_boosted_v2"
  "M2000|M2000_v2,M2000_boosted|M2000_v2,M2000_boosted"
)
export VK_PARALLEL=${VK_PARALLEL:-8}          # local parallel fits per mass (keep total <= ~24 on uaf-4)
export VK_NTOYS_SATGOF=${VK_NTOYS_SATGOF:-500}    # toys for the expected saturated-GoF distribution
