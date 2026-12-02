# Set up a CMSSW environment.   usage: source env_cmssw.sh [CMSSW area]   (default: $VK_CMSSW, from config.sh)
# An argument that is not a CMSSW area is ignored (a sourced file sees the caller's arguments, e.g. the stage name of vk_run.sh).
# The architecture is read from the area itself, so the same file works for CMSSW_16_0_0 (gcc13) and CMSSW_14_1_0_pre4 (gcc12).
if [ -n "$1" ] && [ -d "$1/src" ]; then _vk_area=$1; else _vk_area=$VK_CMSSW; fi
source /cvmfs/cms.cern.ch/cmsset_default.sh
export SCRAM_ARCH=$(ls "$_vk_area/.SCRAM" 2>/dev/null | grep -m1 -E '^(el|slc|cc)[0-9]')
pushd "$_vk_area/src" > /dev/null && eval $(scramv1 runtime -sh) && popd > /dev/null
unset _vk_area
