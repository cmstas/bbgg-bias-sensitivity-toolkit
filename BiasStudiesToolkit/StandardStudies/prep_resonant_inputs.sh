#!/bin/bash
# Inputs for the resonant bias suite (same recipe as M900_v4_dropfunc):
#   <TAG>_dropfunc/Datacard.txt   card with absolute shape paths
#   <TAG>_dropfunc/Datacard.root  text2workspace.py -m 125
#   higgsCombine_initial.MultiDimFit.mH125.root + pdfindex.json
#       (RunBiasInSignificance.py --mode setup --MH 125 --initial-fit-param lumi_13TeV_corr_151617)
#   bestfit_pdfindices.sh         (get_bestfit_pdfindices.py)
# Usage: prep_resonant_inputs.sh <TAG> <card.txt>
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TAG="$1"; CARD="$(readlink -f "$2")"; CARDDIR="$(dirname "$CARD")"
source /home/users/jachisma/HH/finalfits/setup_ff.sh /home/users/jachisma/HH/finalfits/CMSSW_14_1_0_pre4 >/dev/null 2>&1 \
    || { echo "[ERROR] CMSSW setup failed"; exit 1; }
D="$HERE/${TAG}_dropfunc"; mkdir -p "$D" && cd "$D" || exit 1
sed -E "s#^(shapes +[^ ]+ +[^ ]+ +)\./#\1$CARDDIR/#" "$CARD" > Datacard.txt
text2workspace.py Datacard.txt -m 125 -o Datacard.root > t2w.log 2>&1 || { echo "[ERROR] t2w $TAG"; exit 1; }
python3 "$HERE/RunBiasInSignificance.py" --inputWSFile Datacard.root --mode setup --MH 125 \
    --initial-fit-param lumi_13TeV_corr_151617 > setup.log 2>&1 || { echo "[ERROR] setup $TAG"; exit 1; }
python3 "$HERE/get_bestfit_pdfindices.py" higgsCombine_initial.MultiDimFit.mH125.root > bestfit_pdfindices.sh \
    || { echo "[ERROR] bestfit $TAG"; exit 1; }
echo "=== $TAG inputs ready"; cat pdfindex.json; echo
