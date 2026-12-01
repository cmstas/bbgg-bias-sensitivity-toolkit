#!/bin/bash
# usage: collect_plot.sh <name> <multimass dir> [r0 dir]
source /cvmfs/cms.cern.ch/cmsset_default.sh
D00=$PWD; source $VK_ENV; cd $D00
N=$1; D=$2; D0=$3
python3 $VK_KIT/bias/collect.py multimass $D results/$N.json $D0 > results/collect_$N.log 2>&1
python3 $VK_KIT/bias/plot.py results/$N.json results/plots_$N $D/ws >> results/collect_$N.log 2>&1
python3 - > results/summary_$N.txt <<PY
import json; d = json.load(open("results/$N.json"))
for r in d["sig"]:
    print("S", r["cat"], r["truth"], "env" if r["in_env"] else "extra", r["r_label"], r["n"], "P2 %.4f/%.4f" % (r["P_ana_2"], r["P_truth_2"]), "P2.5 %.4f/%.4f" % (r["P_ana_2.5"], r["P_truth_2.5"]), "dZ %+.3f" % r["mean_dZ"], "medZ %.2f/%.2f" % (r["median_Z_ana"], r["median_Z_truth"]))
for r in d["mu"]:
    print("M", r["cat"], r["mode"], r["truth"], r["r_label"], r["n_toys"], "fix %+.3f+-%.3f good %+.3f" % (r["median_fixed"], r["err_median"], r["median_good"]), "fail", r["n_failed"], "rmin", r["n_at_rmin"], "rmax", r["n_at_rmax"])
PY
echo DONE $N >> results/collect_$N.log
