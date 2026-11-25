#!/bin/bash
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
# Usage: nohup ./run_resonant_bias_suite.sh <TAG> <card.txt> <r_exp> "<title>" > <TAG>_suite.log 2>&1 &
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TAG="$1"; CARD="$(readlink -f "$2")"; REXP="$3"; TITLE="${4:-$TAG}"
CARDDIR="$(dirname "$CARD")"
SRC="$HERE/${TAG}_dropfunc"
WS="$SRC/Datacard.root"
MH=125
INITPAR=lumi_13TeV_corr_151617
SIG_MAXJOBS=${SIG_MAXJOBS:-80}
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

run_pulls() {  # dropdir fulldir extra-args...
    local DROP_DIR="$1" FULL_DIR="$2"; shift 2
    local COMMON="--r-expected $REXP --fixed-pull 5 --ntoys 1000 --run --parallel $*"
    mkdir -p "$DROP_DIR" "$FULL_DIR"
    for c in $MULTI; do
        ( cd "$DROP_DIR" && "$HERE/run_dropfunc_envelope_bias.sh" --ws "$WS" --datacard "$SRC/Datacard.txt" \
              --cat $c $COMMON $BESTARGS > "dropfunc_$c.log" 2>&1
          echo "=== $(date) dropfunc $c finished (rc=$?) ===" ) &
        for mode in wrongfit samefit; do
            ( cd "$FULL_DIR" && "$HERE/run_full_envelope_bias.sh" --ws "$WS" --cat $c --fit-mode $mode $COMMON \
                  --max-jobs 12 $BESTARGS > "fullenv_${mode}_$c.log" 2>&1
              echo "=== $(date) full-envelope $mode $c finished (rc=$?) ===" ) &
        done
    done
    for c in $CATS; do
        ( cd "$FULL_DIR" && "$HERE/run_full_envelope_bias.sh" --ws "$WS" --cat $c --fit-mode envelope $COMMON \
              --max-jobs 8 $BESTARGS > "fullenv_envelope_$c.log" 2>&1
          echo "=== $(date) full-envelope envelope $c finished (rc=$?) ===" ) &
    done
    wait
}

# ---- A. r_inj = 0, r_exp ---------------------------------------------------------
echo "=== $(date) A: pull tests, r_inj = 0 and $REXP ==="
run_pulls "$SRC" "$HERE/${TAG}_fullenv"
echo "=== $(date) A done ==="

# ---- B. r_inj = 0 with rMin floor -------------------------------------------------
FLOOR=$(python3 "$HERE/zero_density_r.py" "$WS" 2>/dev/null)
echo "=== $(date) B: pull tests, r_inj = 0, rMin floor auto ($FLOOR) ==="
run_pulls "$HERE/${TAG}_dropfunc_rMinPos" "$HERE/${TAG}_fullenv_rMinPos" --r-values 0 --r-min-floor auto
echo "=== $(date) B done ==="

# ---- C. bias in significance -------------------------------------------------------
# job: <outdir> <cfg> <j> <ntoys> <seed>; cfg dir holds the initial fit, initial_float.root, fixed_indices.txt
sigjob() {
    local d="$1/$2" j="$3" per="$4" seed="$5"
    [ -f "$d/initial_ok" ] || return 1
    local set_idx frz_idx
    set_idx=$(cat "$d/fixed_indices.txt"); frz_idx=$(echo "$set_idx" | sed 's/=[0-9]*//g')
    mkdir -p "$d/jobs/j$j" && cd "$d/jobs/j$j" || return 1
    combine -m $MH -d "$d/higgsCombine_initial.MultiDimFit.mH$MH.root" -M GenerateOnly --setParameters MH=$MH \
        --freezeParameters MH --expectSignal 0 -n _toy_ --saveToys --snapshotName MultiDimFit -t $per -s $seed > gen.log 2>&1 \
        && mv higgsCombine_toy_*.root toys.root || { echo "[ERROR] $2 job $j generate"; return 1; }
    combine -m $MH -d "$d/higgsCombine_initial.MultiDimFit.mH$MH.root" -M Significance --snapshotName MultiDimFit \
        --cminDefaultMinimizerStrategy 0 --setParameters MH=$MH,$set_idx --expectSignal 0 --freezeParameters MH,$frz_idx \
        -n _fixed_ -t $per $XRTD --toysFile toys.root --X-rtd ADDNLL_RECURSIVE=1 -s $seed > fixed.log 2>&1 \
        && mv higgsCombine_fixed_*.root fit_fixed.root
    combine -m $MH -d "$d/initial_float.root" -M Significance --snapshotName MultiDimFit --cminDefaultMinimizerStrategy 0 \
        --setParameters MH=$MH --expectSignal 0 --freezeParameters MH -n _envelope_ -t $per \
        $XRTD --toysFile toys.root --X-rtd ADDNLL_RECURSIVE=1 -s $seed > envelope.log 2>&1 \
        && mv higgsCombine_envelope_*.root fit_envelope.root
    echo "=== $(date) $2 job $j done ==="
}
export -f sigjob; export MH XRTD

# initial fit to data: <cfgdir> <ws> <set_idx for the fixed fits> <truth set (",pi=i" or "")> <truth freeze>
initfit() {
    local d="$1" ws="$2" set_idx="$3" xset="$4" xfrz="$5"
    mkdir -p "$d/jobs"; cd "$d" || return 1
    echo "$set_idx" > fixed_indices.txt
    combine -m $MH -d "$ws" -M MultiDimFit --cminDefaultMinimizerStrategy 0 \
        --setParameters MH=$MH,r=0$xset --freezeParameters MH,r$xfrz -P $INITPAR \
        -n _initial --saveWorkspace --saveSpecifiedIndex $(echo "$set_idx" | sed 's/=[0-9]*//g') $XRTD > initial.log 2>&1 \
        || { echo "[ERROR] initial fit $d"; return 1; }
    python3 - "$set_idx" <<'EOF' >> initial.log 2>&1 || { echo "[ERROR] index check $d"; return 1; }
import sys, ROOT
want = dict(kv.split("=") for kv in sys.argv[1].split(","))
f = ROOT.TFile("higgsCombine_initial.MultiDimFit.mH125.root")
t = f.Get("limit"); t.GetEntry(0)
got = {k: int(getattr(t, k)) for k in want}
print("indices in snapshot:", got)
sys.exit(0 if all(got[k] == int(v) for k, v in want.items()) else 1)
EOF
    python3 "$HERE/unfreeze_pdfindex.py" higgsCombine_initial.MultiDimFit.mH$MH.root initial_float.root >> initial.log 2>&1 \
        || { echo "[ERROR] unfreeze $d"; return 1; }
    touch initial_ok
}

merge_plot() {  # cfgdir
    ( cd "$1" && hadd -f fit_fixed.root jobs/j*/fit_fixed.root > hadd.log 2>&1 \
        && hadd -f fit_envelope.root jobs/j*/fit_envelope.root >> hadd.log 2>&1 \
        && python3 "$HERE/SummaryBiasSignificance.py" --use-mplhep > summary.log 2>&1 \
        && echo "=== $(basename "$1") plotted ===" ) || echo "[ERROR] merge/plot $1"
}

echo "=== $(date) C: bias in significance ==="
ALLIDX=$(for c in $CATS; do printf "pdfindex_hgg_%s_13TeV=%s," $c ${BEST[$c]}; done); ALLIDX=${ALLIDX%,}

# C1. base, 2000 toys in 40 jobs (seeds 123456...), from the setup fit (everything floating)
SB="$HERE/${TAG}_sigbias"; mkdir -p "$SB/jobs"
ln -sf "$SRC/higgsCombine_initial.MultiDimFit.mH$MH.root" "$SB/"
cp "$SRC/pdfindex.json" "$SB/"; echo "$ALLIDX" > "$SB/fixed_indices.txt"
cp "$SRC/higgsCombine_initial.MultiDimFit.mH$MH.root" "$SB/initial_float.root"; touch "$SB/initial_ok"
SBCFG=$(basename "$SB")
for j in $(seq 1 40); do echo "$HERE $SBCFG $j 50 $((123455 + j))"; done \
    | xargs -P $SIG_MAXJOBS -L 1 bash -c 'sigjob $0 $1 $2 $3 $4' > "$SB/jobs.log" 2>&1
merge_plot "$SB"

# C2. truths (full combination) and C3. percat (standalone cards)
TR="$HERE/${TAG}_sigbias_truths"; PC="$HERE/${TAG}_sigbias_percat"; mkdir -p "$TR" "$PC/ws"
TCFGS="base"
for c in $MULTI; do
    for fn in $(awk -v c=$c '$1==c{print $2":"$3}' "$ENV"); do
        [ "${fn#*:}" = "${BEST[$c]}" ] || TCFGS+=" ${c}_${fn%:*}"
    done
done
PCFGS=$(awk '{print $1"_"$2}' "$ENV" | sort -V)
idx_of() { awk -v c="$1" -v f="$2" '$1==c && $2==f{print $3}' "$ENV"; }
echo "    truths: $TCFGS"; echo "    percat: $(echo $PCFGS)"

for c in $CATS; do
    ( cd "$CARDDIR" && text2workspace.py "Datacard_2016-2025_$c.txt" -m $MH -o "$PC/ws/$c.root" > "$PC/ws/t2w_$c.log" 2>&1 \
        || echo "[ERROR] text2workspace $c" ) &
done
for cfg in $TCFGS; do
    (
        if [ "$cfg" = base ]; then initfit "$TR/$cfg" "$WS" "$ALLIDX" "" ""
        else
            tc=${cfg%_*}; ti=$(idx_of $tc ${cfg##*_}); pi="pdfindex_hgg_${tc}_13TeV"
            initfit "$TR/$cfg" "$WS" "$(echo "$ALLIDX" | sed "s/$pi=[0-9]*/$pi=$ti/")" ",$pi=$ti" ",$pi"
        fi && echo "=== initial truths $cfg ok ==="
    ) &
done
wait
for cfg in $PCFGS; do
    ( c=${cfg%_*}; ti=$(idx_of $c ${cfg##*_}); pi="pdfindex_hgg_${c}_13TeV"
      initfit "$PC/$cfg" "$PC/ws/$c.root" "$pi=$ti" ",$pi=$ti" ",$pi" && echo "=== initial percat $cfg ok ===" ) &
done
wait

echo "=== $(date) launching significance toys ==="
{ for cfg in $TCFGS; do for j in $(seq 1 20); do echo "$TR $cfg $j 1000 $((200000 + j))"; done; done
  for cfg in $PCFGS; do for j in $(seq 1 20); do echo "$PC $cfg $j 1000 $((300000 + j))"; done; done; } \
    | xargs -P $SIG_MAXJOBS -L 1 bash -c 'sigjob $0 $1 $2 $3 $4' > "$HERE/${TAG}_sigbias_jobs.log" 2>&1
for cfg in $TCFGS; do merge_plot "$TR/$cfg"; done
for cfg in $PCFGS; do merge_plot "$PC/$cfg"; done
python3 "$HERE/plot_sigbias_truths.py" "$TR" --title "$TITLE: bias in significance per truth model"
python3 "$HERE/plot_sigbias_truths.py" "$PC" --title "$TITLE, each category fitted on its own: bias in significance per truth model"
echo "=== $(date) C done ==="

# ---- D. tables -----------------------------------------------------------------
python3 "$HERE/organize_plots_by_r.py" "$SRC" "$HERE/${TAG}_fullenv" "$HERE/${TAG}_dropfunc_rMinPos" "$HERE/${TAG}_fullenv_rMinPos"
rm -rf "${TAG}_median_tables_png" "${TAG}_rMinPos_median_tables_png"
python3 "$HERE/make_median_tables.py" --fullenv-dir "${TAG}_fullenv" --dropfunc-dir "${TAG}_dropfunc" \
    --bestfit-cache "$SRC/bestfit_pdfindices.sh" -o "${TAG}_median_tables.md" --png-dir "${TAG}_median_tables_png" 2>&1 | grep -v -E 'Warning|setattr|return self'
python3 "$HERE/make_median_tables.py" --fullenv-dir "${TAG}_fullenv_rMinPos" --dropfunc-dir "${TAG}_dropfunc_rMinPos" \
    --bestfit-cache "$SRC/bestfit_pdfindices.sh" --label "rMin floor $FLOOR" \
    -o "${TAG}_rMinPos_median_tables.md" --png-dir "${TAG}_rMinPos_median_tables_png" 2>&1 | grep -v -E 'Warning|setattr|return self'
echo "=== $(date) all $TAG checks finished ==="
