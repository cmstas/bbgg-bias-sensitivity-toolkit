#!/bin/bash
# Validation of the X->HH->bbgg resonant statistical model, blinded.   usage: ./vk_run.sh <stage> [mass]   (edit config.sh first)
# Stages, in order (each reads what the previous ones wrote in $VK_WORK):
#   check      combine has the RooDoubleCBFast fix (n ~ 1 and large n), plus every DCB of the full cards after "setup"
#   envelopes  rebuild fTest with the fixed goodness of fit (saturated chi2 on sidebands, p > 0.01), rerun it for every
#              card tag, card area with the new envelopes (used by all later stages); results/envelope_changes.txt
#   tarball    CMSSW tarball for condor jobs
#   setup      full card per mass, workspace, background norms from sideband counts, Asimov expected limits;
#              per-category workspaces, truths, job lists (bias tests)
#   ftest      fTest reproduction + sideband goodness of fit (saturated / Baker-Cousins, toys), every category
#   impacts    blinded pulls, constraints, impacts, uncertainty breakdown (Asimov at r = r_exp)
#   satgof     expected distribution of the full-card saturated GoF statistic (pre-fit toys; observed value only at unblinding)
#   rphys      physical lower bound on r (s + b >= 0) per channel and for the combined fit
#   bias1      submit: per-category tests, low-count true-function fits, toys-vs-asymptotic (condor)
#   collect1   collect bias1 (needs the condor jobs finished)
#   bias2      submit: combined-card bias test + leave-one-out (needs collect1 for the coherent configurations)
#   collect2   collect bias2 + bias of the statistical method itself
#   limcov     coverage of the 95% CL asymptotic limit at r_exp and 2 r_exp (local jobs; VK_LIMCOV_JOBS x VK_LIMCOV_TOYS toys)
#   lowyield   submit: low-yield categories with the background x10 (B2G low-yield check; needs the bias1 x1 jobs)
#   collect_lowyield  collect lowyield and the x1 low-yield jobs of bias1
#   report     print every summary
#   unblind    ONLY with VK_UNBLIND=yes and the analysis' approval: observed GoF, pulls and impacts on data
set -e
source "${VK_CONFIG:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/config.sh}"
STAGE=$1; ONLY=$2
source "$VK_ENV" "$VK_CMSSW" > /dev/null 2>&1
# combineTool.py and plotImpacts.py ship with combine since v10; VK_CH (a CombineHarvester area) only overrides them
if [ -n "$VK_CH" ]; then export PYTHONPATH=$VK_CH/python:$PYTHONPATH
  export VK_COMBINETOOL="python3 $(ls $VK_CH/bin/*/combineTool.py | head -1)" VK_PLOTIMPACTS="python3 $(ls $VK_CH/bin/*/plotImpacts.py | head -1)"; fi
mkdir -p $VK_WORK/{full,multimass,combmu,results,logs}; cd $VK_WORK
echo "[vk] cards from $VK_FF" >&2
masses(){ for e in "${MASSES[@]}"; do IFS='|' read -r N FT TT <<< "$e"; [ -n "$ONLY" ] && [ "$ONLY" != "$N" ] && continue; echo "$N $FT $TT"; done; }
sub(){ L=$1; shift; if [ -n "$VK_DRYRUN" ]; then echo "[dry run] $L: condor_submit $* in $PWD ($( [ -f ids.txt ] && wc -l < ids.txt || echo "queue from the submit file") jobs)"; return 0; fi; out=$(condor_submit -append "max_materialize = ${VK_MAXJOBS:-300}" "$@" | tail -1); echo "$L $out"; c=$(echo "$out" | grep -o "cluster [0-9]*" | awk '{print $2}'); [ -n "$c" ] && echo "$c $L" >> $VK_WORK/clusters.txt; }
XR="--cminDefaultMinimizerStrategy 0 --X-rtd MINIMIZER_freezeDisassociatedParams --X-rtd MINIMIZER_multiMin_hideConstants --X-rtd MINIMIZER_multiMin_maskConstraints"
case $STAGE in
check)
  python3 $VK_KIT/vk_check_dcb.py
  for d in full/*/; do [ -f $d/ws.root ] && python3 $VK_KIT/vk_check_dcb.py $d/ws.root; done; true ;;
envelopes)
  ( source $VK_KIT/env_cmssw.sh "$VK_FTEST_CMSSW" > /dev/null 2>&1; bash $VK_KIT/envelopes/build_and_run.sh )   # fTest in the flashggFinalFit CMSSW
  echo "Later stages now use VK_FF=$VK_WORK/fixed_envelopes (rerun setup and everything after it)." ;;
tarball)
  T=$VK_WORK/$(basename $VK_TARBALL); B=$CMSSW_BASE
  # the worker needs .SCRAM (scramv1 runtime), external and cfipython as well, not only lib/bin/python
  N=$(basename $B); L=$(for d in .SCRAM bin config external lib python cfipython src/HiggsAnalysis; do [ -e $B/$d ] && echo $N/$d; done)
  tar czf $T -C $(dirname $B) --exclude='.git' --exclude='*/tmp' --exclude='*/data/tutorials' --exclude='*/test' $L
  gzip -t $T && echo "[vk] tarball OK: $(echo $L | wc -w) directories of $N"
  mkdir -p $(dirname $VK_TARBALL); cp $T $VK_TARBALL; ls -la $VK_TARBALL ;;
setup)
  masses | while read N FT TT; do
    nice -n 19 python3 $VK_KIT/bias/scan_setup_fix.py full $N $FT
    nice -n 19 python3 $VK_KIT/bias/mm_setup.py $N multimass/$N $FT $TT > logs/setup_$N.log 2>&1 || { echo "per-category setup failed for $N"; tail logs/setup_$N.log; }
  done ;;
ftest)
  masses | while read N FT TT; do
    mkdir -p full/$N/gof
    for ch in $(grep "^shapes *bkg_mass" full/$N/comb.txt | awk '{print $3}'); do
      nice -n 19 python3 -u $VK_KIT/vk_sideband_gof.py full/$N/comb.txt full/$N/gof/$ch.json --chan $ch > full/$N/gof/$ch.log 2>&1 &
    done; wait
    python3 -c "import json,glob; d={}; [d.update(json.load(open(f))) for f in sorted(glob.glob('full/$N/gof/*.json'))]; json.dump(d, open('results/sideband_gof_$N.json','w'), indent=1)"
    cat full/$N/gof/*.log > results/sideband_gof_$N.txt; echo "$N: results/sideband_gof_$N.txt"
  done ;;
impacts)
  masses | while read N FT TT; do nice -n 19 python3 $VK_KIT/vk_impacts.py full/$N --parallel $VK_PARALLEL | tee results/impacts_$N.txt; cp full/$N/impacts/summary.json results/impacts_$N.json; done ;;
satgof)
  masses | while read N FT TT; do (cd full/$N && nice -n 19 combine -M GoodnessOfFit --algo saturated -d ws.root -m 125 -t $VK_NTOYS_SATGOF -s 4242 \
      --setParameters $(cat setp.txt) --freezeParameters MH $XR -n _satgof_exp > satgof.log 2>&1 && echo "$N: full/$N/higgsCombine_satgof_exp.GoodnessOfFit.mH125.4242.root") & done; wait ;;
rphys)
  masses | while read N FT TT; do python3 $VK_KIT/vk_rphys.py full/$N/ws.root $(cat full/$N/setp.txt) | tee results/rphys_$N.txt; done ;;
bias1)
  [ -r "$VK_TARBALL" ] || { echo "VK_TARBALL not found: $VK_TARBALL (run ./vk_run.sh tarball, or set it)"; exit 1; }
  masses | while read N FT TT; do
    P=$VK_WORK/multimass/$N; O=multimass/${N}_p; mkdir -p $O/logs; cp $P/info.json $O/
    (cd $P && tar czf $VK_WORK/$O/ws.tgz ws/gen_cat*.root ws/cat*.root)
    python3 - $P $O <<'PY'
import json, re, sys
P, O = sys.argv[1:3]; info = json.load(open(f"{P}/info.json"))["cats"]; keep = []
for l in open(f"{P}/jobs.txt"):
    m = re.search(r"/(sig|mu)/(cat\d(?:Resolved|Boosted))/(?:envelope/|samefit/)?t(\d+)_\w+/(r\d)/", l)
    if m and int(m.group(3)) < info[m.group(2)]["n_envelope"]: keep.append(l)
open(f"{O}/pcjobs.txt", "w").writelines(keep); open(f"{O}/ids.txt", "w").write("\n".join(map(str, range(len(keep)))) + "\n"); print(O, len(keep), "jobs")
PY
    (cd $O && sub "pc_$N" PREFIX=$P $VK_KIT/bias/pc_fix.sub)
    if python3 $VK_KIT/bias/lsmu_setup.py $N && [ -s multimass/${N}_lsmu/pcjobs.txt ]; then
      (cd $P && tar czf $VK_WORK/multimass/${N}_lsmu/ws.tgz ws/gen_cat*.root ws/cat*.root)
      (cd multimass/${N}_lsmu && sub "lsmu_$N" PREFIX=$P $VK_KIT/bias/pc_fix.sub)
    fi
    (cd full/$N && mkdir -p logs && sub "scanhn_$N" $VK_KIT/bias/scan_hn_fix.sub && sub "scansig_$N" $VK_KIT/bias/scan_sig_fix.sub)
  done
  echo "At most VK_MAXJOBS (default 300) jobs per cluster are materialised at once (keeps the uaf-4 schedd light)." ;;
collect1)
  masses | while read N FT TT; do
    for T in ${N}_p ${N}_lsmu; do for t in multimass/$T/out_*.tgz; do [ -f $t ] && tar xzf $t -C multimass/$T --strip-components=1 2>/dev/null; done; done
    (cd $VK_WORK && bash $VK_KIT/bias/collect_plot_p.sh $N multimass/${N}_p); cat results/summary_$N.txt | head -50
    python3 $VK_KIT/bias/paired_generic.py ${N}_p results/paired_$N.json || true
  done
  python3 $VK_KIT/bias/scan_collect.py full results/toys_vs_asymptotic.json ;;
bias2)
  [ -r "$VK_TARBALL" ] || { echo "VK_TARBALL not found: $VK_TARBALL (run ./vk_run.sh tarball, or set it)"; exit 1; }
  masses | while read N FT TT; do
    NT=${VK_COMB_TOYS:-250}   # toys per job (divides 500): fewer for masses with large categories, so jobs stay short
    nice -n 19 python3 $VK_KIT/bias/combmu_setup.py multimass/$N results/$N.json combmu/$N $((1000 / NT)) $NT
    awk -v n=$((500 / NT)) '$2 < n' combmu/$N/condor_list.txt > combmu/$N/list_500.txt      # 500 toys per configuration and injection
    (cd combmu/$N && mkdir -p logs && sub "comb_$N" NT=$NT LIST=list_500.txt $VK_KIT/bias/combmu_fix.sub)
    nice -n 19 python3 $VK_KIT/bias/loo_build.py multimass/$N combmu/$N && [ -d combmu/$N/loo ] && (cd combmu/$N/loo && mkdir -p logs && sub "loo_$N" NT=$NT LIST=condor_list.txt $VK_KIT/bias/loo_fix.sub) || true
  done ;;
collect2)
  MB=""
  masses | while read N FT TT; do
    python3 $VK_KIT/bias/combmu_collect.py combmu/$N results/combmu_$N.json
    [ -d combmu/$N/loo ] && python3 $VK_KIT/bias/loo_collect.py combmu/$N results/loo_$N.json || true
  done
  export VK_COMB_SUFFIX=""
  export VK_MB_DIRS=$(for e in "${MASSES[@]}"; do IFS='|' read -r N FT TT <<< "$e"; echo -n "$N:${N}_p,${N}_lsmu;"; done | sed 's/;$//')
  python3 $VK_KIT/bias/method_bias.py results/method_bias.json ;;
limcov)
  masses | while read N FT TT; do
    R1=$(grep -o "Expected 50.0%: r < [0-9.eE+-]*" full/$N/asym.txt | awk '{print $NF}'); [ -n "$R1" ] || { echo "$N: no r_exp in full/$N/asym.txt (run setup)"; continue; }
    for X in 1 2; do R=$(python3 -c "print($X * $R1)"); TAG=${N}_r${X}x${VK_LIMCOV_TAG:+_$VK_LIMCOV_TAG}
      echo "[vk] $N: limit coverage at R = $R ($TAG), ${VK_LIMCOV_JOBS:-20} x ${VK_LIMCOV_TOYS:-25} toys"
      seq 0 $((${VK_LIMCOV_JOBS:-20} - 1)) | xargs -P $VK_PARALLEL -I{} nice -n 19 bash $VK_KIT/vk_limit_coverage.sh $VK_WORK/full/$N $R $TAG {} ${VK_LIMCOV_TOYS:-25} > logs/limcov_$TAG.log 2>&1 || echo "[vk] some coverage jobs failed (logs/limcov_$TAG.log); the collector counts them"
    done
    python3 $VK_KIT/vk_limit_coverage_collect.py full/$N --json results/limit_coverage_$N.json | tee results/limit_coverage_$N.txt
  done ;;
lowyield)
  [ -r "$VK_TARBALL" ] || [ -n "$VK_DRYRUN" ] || { echo "VK_TARBALL not found: $VK_TARBALL (run ./vk_run.sh tarball, or set it)"; exit 1; }
  masses | while read N FT TT; do
    P=$VK_WORK/multimass/$N; O=multimass/${N}_lsmu_x10
    VK_BKGSCALE=10 python3 $VK_KIT/bias/lsmu_setup.py $N || continue
    [ -s $O/pcjobs.txt ] || { echo "$N: no low-yield categories"; continue; }
    (cd $P && tar czf $VK_WORK/$O/ws.tgz ws/gen_cat*.root ws/cat*.root)
    (cd $O && sub "lsmu10_$N" PREFIX=$P $VK_KIT/bias/pc_fix.sub)
  done ;;
collect_lowyield)
  masses | while read N FT TT; do
    O=multimass/${N}_lsmu_x10; [ -d $O ] || continue
    for t in $O/out_*.tgz; do [ -f $t ] && tar xzf $t -C $O --strip-components=1 2>/dev/null; done
    if [ -d multimass/${N}_lsmu ] && [ ! -e multimass/${N}_lsmu/mu_x10 ]; then ln -s ../${N}_lsmu_x10/mu_x10 multimass/${N}_lsmu/mu_x10; fi
  done
  L=$(masses | while read N FT TT; do if [ -f multimass/${N}_lsmu/info.json ]; then echo $VK_WORK/multimass/${N}_lsmu; fi; done)
  if [ -n "$L" ]; then (cd results && python3 $VK_KIT/vk_lowyield.py $L | tee lowyield.txt); else echo "no low-yield outputs (run bias1, collect1, lowyield first)"; fi ;;
report)
  for f in results/*.txt; do echo "=== $f"; cat $f; done ;;
unblind)
  [ "$VK_UNBLIND" = "yes" ] || { echo "Refusing: set VK_UNBLIND=yes only after the analysis is approved for unblinding."; exit 1; }
  masses | while read N FT TT; do (cd full/$N
    combine -M GoodnessOfFit --algo saturated -d ws.root -m 125 --setParameters MH=125 --freezeParameters MH $XR -n _satgof_obs > satgof_obs.log 2>&1
    combine -M GoodnessOfFit --algo saturated -d ws.root -m 125 -t $VK_NTOYS_SATGOF -s 4343 --toysFrequentist --setParameters MH=125 --freezeParameters MH $XR -n _satgof_freq > satgof_freq.log 2>&1
    combine -M FitDiagnostics -d ws.root -m 125 --setParameters MH=125 --freezeParameters MH $XR --robustFit 1 -n _data > fitdiag_data.log 2>&1
    python3 $CMSSW_BASE/src/HiggsAnalysis/CombinedLimit/test/diffNuisances.py fitDiagnostics_data.root -a > pulls_data.txt 2>&1 || true
    echo "$N: observed GoF, data pulls in full/$N") ; done ;;
*) sed -n 2,22p $0; exit 1 ;;
esac
