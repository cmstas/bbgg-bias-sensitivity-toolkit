#!/bin/bash
# r_inj = r_exp ONLY (no floor: rMin = 0 there), all four fit types, ~MAXCORES cores.
# Outputs in <TAG>_fullenv and <TAG>_dropfunc (the no-floor folders), tables <TAG>_rexp_median_tables.*
# Derived from the REDUCED variant of run_resonant_bias_suite.sh (used for M500_v7_res, whose fits are
# ~30 s/toy): at most ~MAXCORES (default 40) combine processes at a time;
#   pulls: r_inj = 0 with the rMin floor only, modes envelope / samefit / dropfunc / wrongfit
#          (no no-floor run, no r_inj = r_exp), 1000 toys;
#   no significance-bias tests.
# Original description follows.
#
# Every bias check that was run on M900_v4 resolved, for another resonant card,
# with the same settings (see M900_v4_res_bias_checks.md):
#   A. r_inj = 0 and r_exp, fit window r_inj -/+ r_exp, 1000 toys:
#        dropfunc, full-envelope envelope / wrongfit / samefit
#        (run_M900_v4_res_all.sh + run_M900_v4_res_samefit.sh)
#   B. r_inj = 0 only, --r-min-floor auto, same four tests (run_M900_v4_res_rMinPos.sh)
#   C. bias in significance, HIG-22-012 style:
#        base  : 2000 toys, every category at its best fit (run_M900_v4_res_sigbias.sh)
#        truths: 20000 toys per truth, full combination (run_M900_v4_res_sigbias_truths.sh)
#        percat: 20000 toys per truth, each category fitted alone (run_M900_v4_res_sigbias_percat.sh)
#      Envelope fits start from a copy of the initial workspace with every
#      pdfindex unfrozen (the run_M900_v4_res_sigbias_refit_envelope.sh fix built in).
#   D. median tables + plots sorted by r (queue_M900_v4_tables.sh)
# Categories whose envelope has a single function get only the envelope-mode
# and significance tests (nothing to drop, swap or freeze).
#
# Inputs from prep_resonant_inputs.sh in <TAG>_dropfunc/.
# Usage: nohup ./run_resonant_bias_suite_rexp.sh <TAG> <card.txt> <r_exp> "<title>" > <TAG>_suite.log 2>&1 &
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TAG="$1"; CARD="$(readlink -f "$2")"; REXP="$3"; TITLE="${4:-$TAG}"
CARDDIR="$(dirname "$CARD")"
SRC="$HERE/${TAG}_dropfunc"
WS="$SRC/Datacard.root"
MH=125
INITPAR=lumi_13TeV_corr_151617
MAXCORES=${MAXCORES:-40}
XRTD="--X-rtd MINIMIZER_freezeDisassociatedParams --X-rtd MINIMIZER_multiMin_hideConstants --X-rtd MINIMIZER_multiMin_maskConstraints --X-rtd MINIMIZER_multiMin_maskChannels=2"

source /home/users/jachisma/HH/finalfits/setup_ff.sh /home/users/jachisma/HH/finalfits/CMSSW_14_1_0_pre4 >/dev/null 2>&1 \
    || { echo "[ERROR] CMSSW setup failed"; exit 1; }
cd "$HERE" || exit 1
for f in "$WS" "$SRC/higgsCombine_initial.MultiDimFit.mH$MH.root" "$SRC/bestfit_pdfindices.sh" "$SRC/pdfindex.json"; do
    [ -f "$f" ] || { echo "[ERROR] missing $f (run prep_resonant_inputs.sh)"; exit 1; }
done

# ---- envelopes: "cat func idx" ------------------------------------------------
ENV="$SRC/envelopes.txt"
python3 "$HERE/list_envelopes.py" "$WS" > "$ENV" || { echo "[ERROR] list_envelopes"; exit 1; }
CATS=$(awk '{print $1}' "$ENV" | sort -u | sort -V)
MULTI=$(awk '{n[$1]++} END{for (c in n) if (n[c] > 1) print c}' "$ENV" | sort -V)
declare -A BEST
for c in $CATS; do BEST[$c]=$(python3 -c "import json;print(int(json.load(open('$SRC/pdfindex.json'))['pdfindex_hgg_${c}_13TeV']))"); done
echo "=== $(date) $TAG: r_exp=$REXP, categories: $(echo $CATS), multi-function: $(echo $MULTI)"
for c in $CATS; do echo "    $c: $(awk -v c=$c '$1==c{printf "%s(%s) ", $2, $3}' "$ENV") best=${BEST[$c]}"; done

BESTARGS="--bestfit-ws $SRC/higgsCombine_initial.MultiDimFit.mH$MH.root --bestfit-cache $SRC/bestfit_pdfindices.sh"

# one task = one (test, category) runner; each runs its truths in parallel (<= 6 per r value),
# and 7 tasks at a time keeps the total near MAXCORES
pull_task() {  # test cat
    local t="$1" c="$2" COMMON="--r-expected $REXP --r-values $REXP --fixed-pull 5 --ntoys 1000 --run --parallel"
    if [ "$t" = dropfunc ]; then
        cd "$DROP_DIR" && "$HERE/run_dropfunc_envelope_bias.sh" --ws "$WS" --datacard "$SRC/Datacard.txt" \
            --cat $c $COMMON $BESTARGS > "dropfunc_$c.log" 2>&1
    else
        cd "$FULL_DIR" && "$HERE/run_full_envelope_bias.sh" --ws "$WS" --cat $c --fit-mode $t $COMMON \
            --max-jobs 6 $BESTARGS > "fullenv_${t}_$c.log" 2>&1
    fi
    echo "=== $(date) $t $c finished (rc=$?) ==="
}
export -f pull_task
DROP_DIR="$SRC"; FULL_DIR="$HERE/${TAG}_fullenv"; mkdir -p "$DROP_DIR" "$FULL_DIR"
export HERE REXP WS SRC BESTARGS DROP_DIR FULL_DIR
NTASK=$(( (MAXCORES + 5) / 6 ))
echo "=== $(date) A: pull tests, r_inj = r_exp = $REXP, $NTASK tasks at a time ==="
{ for c in $CATS; do echo "envelope $c"; done
  for c in $MULTI; do echo "samefit $c"; echo "dropfunc $c"; done
  for c in $MULTI; do echo "wrongfit $c"; done; } \
    | xargs -P $NTASK -L 1 bash -c 'pull_task $0 $1'
echo "=== $(date) A (r_exp) done ==="

# ---- C. bias in significance: not run in this reduced variant -------------------

# ---- D. tables -----------------------------------------------------------------
python3 "$HERE/organize_plots_by_r.py" "$SRC" "$HERE/${TAG}_fullenv"
rm -rf "${TAG}_rexp_median_tables_png"
python3 "$HERE/make_median_tables.py" --fullenv-dir "${TAG}_fullenv" --dropfunc-dir "${TAG}_dropfunc" \
    --bestfit-cache "$SRC/bestfit_pdfindices.sh" --label "r_inj = r_exp" -o "${TAG}_rexp_median_tables.md" --png-dir "${TAG}_rexp_median_tables_png" 2>&1 | grep -v -E 'Warning|setattr|return self'
echo "=== $(date) all $TAG r_exp checks finished ==="
