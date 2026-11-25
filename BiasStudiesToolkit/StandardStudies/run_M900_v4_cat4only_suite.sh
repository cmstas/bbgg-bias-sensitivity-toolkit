#!/bin/bash
# M900_v4 resolved, standalone single-category cards:
#   1. cat4Resolved alone (Datacard_2016-2025_cat4Resolved.txt): full pull-bias tests
#      (envelope / samefit / wrongfit / dropfunc), 1000 toys, fit window r_inj -/+ r_exp,
#      r_exp = 2.3672 from the FULL combined card:
#        A. r_inj = 0 and r_exp, no rMin floor        -> <TAG>_dropfunc, <TAG>_fullenv
#        B. r_inj = 0 with the rMin floor computed on the cat4-only workspace
#                                                       -> <TAG>_dropfunc_rMinPos, <TAG>_fullenv_rMinPos
#      + r_fit distributions (plot_rfit_distributions.py) and median tables.
#   2. Bias in significance for cat0Resolved and cat1Resolved, each on its own card
#      (20 x 1000 toys, same recipe as the percat step of run_resonant_bias_suite.sh,
#      new seeds 400001.. so it is independent of the 2026-11-20 M900_v4_sigbias_percat run).
#   3. Slides (PDF) + all plots copied to public_html.
# Safe to run detached: nohup setsid ./run_M900_v4_cat4only_suite.sh > M900_v4_cat4only_suite.log 2>&1 &
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TAG=M900_v4_cat4only
CAT=cat4Resolved
SIGCATS="cat0Resolved cat1Resolved"
REXP=2.3672
CARDDIR=/home/users/jachisma/HH/finalfits/CMSSW_14_1_0_pre4/src/flashggFinalFit/Combine/Datacard_2016-2025_cats_M900_v4
CARD="$CARDDIR/Datacard_2016-2025_${CAT}.txt"
WEB=~/public_html/resonantHHfiles/biasTests/M900_resolved_cat4only_standalone
WEBURL="https://uaf-4.t2.ucsd.edu/~jachisma/resonantHHfiles/biasTests/M900_resolved_cat4only_standalone/"
MH=125
INITPAR=lumi_13TeV_corr_151617
XRTD="--X-rtd MINIMIZER_freezeDisassociatedParams --X-rtd MINIMIZER_multiMin_hideConstants --X-rtd MINIMIZER_multiMin_maskConstraints --X-rtd MINIMIZER_multiMin_maskChannels=2"
NOISE='Warning|setattr|return self'

source /home/users/jachisma/HH/finalfits/setup_ff.sh /home/users/jachisma/HH/finalfits/CMSSW_14_1_0_pre4 >/dev/null 2>&1 \
    || { echo "[ERROR] CMSSW setup failed"; exit 1; }
cd "$HERE" || exit 1
SRC="$HERE/${TAG}_dropfunc"; WS="$SRC/Datacard.root"
echo "=== $(date) $TAG start (host $(hostname), pid $$) ==="

# ---- 0. inputs: card with absolute paths, workspace, fit to data, best-fit index ----
if [ ! -f "$SRC/bestfit_pdfindices.sh" ]; then
    "$HERE/prep_resonant_inputs.sh" "$TAG" "$CARD" || { echo "[ERROR] prep failed"; exit 1; }
fi
python3 "$HERE/list_envelopes.py" "$WS" > "$SRC/envelopes.txt" || { echo "[ERROR] list_envelopes"; exit 1; }
echo "    envelope: $(awk '{printf "%s(%s) ", $2, $3}' "$SRC/envelopes.txt")  best: $(cat "$SRC/pdfindex.json")"
FLOOR=$(python3 "$HERE/zero_density_r.py" "$WS" 2> "$SRC/zero_density_r.log") || { echo "[ERROR] zero_density_r"; exit 1; }
echo "    rMin floor for $CAT alone: $FLOOR ($(cat "$SRC/zero_density_r.log" | tr '\n' ' '))"
BESTARGS="--bestfit-ws $SRC/higgsCombine_initial.MultiDimFit.mH$MH.root --bestfit-cache $SRC/bestfit_pdfindices.sh"

# ---- 1. pull tests, all runners at once (76 GEN+FIT combinations; host has 256 cores) ----
pulls() {  # dropdir fulldir extra-args...
    local DD="$1" FD="$2"; shift 2
    local COMMON="--r-expected $REXP --fixed-pull 5 --ntoys 1000 --run --parallel $*"
    mkdir -p "$DD" "$FD"
    ( cd "$DD" && "$HERE/run_dropfunc_envelope_bias.sh" --ws "$WS" --datacard "$SRC/Datacard.txt" \
          --cat $CAT $COMMON $BESTARGS > "dropfunc_$CAT.log" 2>&1
      echo "=== $(date) $(basename "$DD") dropfunc finished (rc=$?) ===" ) &
    for mode in envelope samefit wrongfit; do
        ( cd "$FD" && "$HERE/run_full_envelope_bias.sh" --ws "$WS" --cat $CAT --fit-mode $mode $COMMON \
              --max-jobs 24 $BESTARGS > "fullenv_${mode}_$CAT.log" 2>&1
          echo "=== $(date) $(basename "$FD") $mode finished (rc=$?) ===" ) &
    done
}

# ---- 2. bias in significance, cat0/cat1 on their own cards (functions from run_resonant_bias_suite.sh) ----
sigjob() {  # <outdir> <cfg> <j> <ntoys> <seed>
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
initfit() {  # <cfgdir> <ws> <set_idx> <truth set> <truth freeze>
    local d="$1" ws="$2" set_idx="$3" xset="$4" xfrz="$5"
    mkdir -p "$d/jobs"; cd "$d" || return 1
    echo "$set_idx" > fixed_indices.txt
    combine -m $MH -d "$ws" -M MultiDimFit --cminDefaultMinimizerStrategy 0 \
        --setParameters MH=$MH,r=0$xset --freezeParameters MH,r$xfrz -P $INITPAR \
        -n _initial --saveWorkspace --saveSpecifiedIndex $(echo "$set_idx" | sed 's/=[0-9]*//g') $XRTD > initial.log 2>&1 \
        || { echo "[ERROR] initial fit $d"; return 1; }
    python3 "$HERE/unfreeze_pdfindex.py" higgsCombine_initial.MultiDimFit.mH$MH.root initial_float.root >> initial.log 2>&1 \
        || { echo "[ERROR] unfreeze $d"; return 1; }
    touch initial_ok
}
export -f sigjob; export MH XRTD HERE

sigbias() {
    local SD="$HERE/M900_v4_sigbias_cat01_standalone"; mkdir -p "$SD/ws"
    local CFGS=""
    for c in $SIGCATS; do
        ( cd "$CARDDIR" && text2workspace.py "Datacard_2016-2025_$c.txt" -m $MH -o "$SD/ws/$c.root" > "$SD/ws/t2w_$c.log" 2>&1 ) \
            || { echo "[ERROR] text2workspace $c"; continue; }
        python3 "$HERE/list_envelopes.py" "$SD/ws/$c.root" > "$SD/ws/envelopes_$c.txt"
        while read -r cc fn idx; do
            pi="pdfindex_hgg_${cc}_13TeV"
            ( initfit "$SD/${cc}_$fn" "$SD/ws/$c.root" "$pi=$idx" ",$pi=$idx" ",$pi" < /dev/null ) && CFGS+=" ${cc}_$fn"
        done < "$SD/ws/envelopes_$c.txt"
    done
    echo "=== $(date) significance configs:$CFGS ==="
    for cfg in $CFGS; do for j in $(seq 1 20); do echo "$SD $cfg $j 1000 $((400000 + j))"; done; done \
        | xargs -P 40 -L 1 bash -c 'sigjob $0 $1 $2 $3 $4' > "$SD/jobs.log" 2>&1
    for cfg in $CFGS; do
        ( cd "$SD/$cfg" && hadd -f fit_fixed.root jobs/j*/fit_fixed.root > hadd.log 2>&1 \
            && hadd -f fit_envelope.root jobs/j*/fit_envelope.root >> hadd.log 2>&1 \
            && python3 "$HERE/SummaryBiasSignificance.py" --use-mplhep > summary.log 2>&1 \
            && echo "=== $cfg plotted ===" ) || echo "[ERROR] merge/plot $cfg"
    done
    python3 "$HERE/plot_sigbias_truths.py" "$SD" --title "M900 v4 resolved, cat0/cat1 each on its own card: bias in significance" 2>&1 | grep -v -E "$NOISE"
    echo "=== $(date) significance done ==="
}

echo "=== $(date) launching pull tests (A: r=0,$REXP no floor; B: r=0 floor $FLOOR) and significance ==="
pulls "$SRC" "$HERE/${TAG}_fullenv"
pulls "$HERE/${TAG}_dropfunc_rMinPos" "$HERE/${TAG}_fullenv_rMinPos" --r-values 0 --r-min-floor auto
( sigbias ) &
wait
echo "=== $(date) all toys done ==="

# ---- 3. plots, tables, slides, web ----
python3 "$HERE/organize_plots_by_r.py" "$SRC" "$HERE/${TAG}_fullenv" "$HERE/${TAG}_dropfunc_rMinPos" "$HERE/${TAG}_fullenv_rMinPos"
python3 "$HERE/plot_rfit_distributions.py" "$SRC" "$HERE/${TAG}_fullenv" "$HERE/${TAG}_dropfunc_rMinPos" "$HERE/${TAG}_fullenv_rMinPos" \
    --floor "$FLOOR" --title-prefix "standalone " 2>&1 | grep -v -E "$NOISE"
rm -rf "${TAG}_median_tables_png" "${TAG}_rMinPos_median_tables_png"
python3 "$HERE/make_median_tables.py" --fullenv-dir "${TAG}_fullenv" --dropfunc-dir "${TAG}_dropfunc" \
    --label "$CAT own card" -o "${TAG}_median_tables.md" --png-dir "${TAG}_median_tables_png" 2>&1 | grep -v -E "$NOISE"
python3 "$HERE/make_median_tables.py" --fullenv-dir "${TAG}_fullenv_rMinPos" --dropfunc-dir "${TAG}_dropfunc_rMinPos" \
    --bestfit-cache "$SRC/bestfit_pdfindices.sh" --label "$CAT own card, rMin floor $FLOOR" \
    -o "${TAG}_rMinPos_median_tables.md" --png-dir "${TAG}_rMinPos_median_tables_png" 2>&1 | grep -v -E "$NOISE"

SLIDES="$HERE/${TAG}_slides.pdf"
python3 "$HERE/make_cat4only_slides.py" --tag $TAG --cat $CAT --rexp $REXP --floor "$FLOOR" --fullcard-floor -0.4958 \
    --sig-dir M900_v4_sigbias_cat01_standalone --card "$CARD" --web "$WEBURL" -o "$SLIDES" 2>&1 | grep -v -E "$NOISE"

# web: <run>/r<value>/<plot folder>/, rfit_plots/, tables, significance, slides
mkdir -p "$WEB"
for run in ${TAG}_dropfunc ${TAG}_dropfunc_rMinPos ${TAG}_fullenv ${TAG}_fullenv_rMinPos; do
    for b in "$HERE/$run"/bias_plots_*/; do
        [ -d "$b" ] || continue
        name=$(basename "$b" | sed -E 's/_rInjPm[0-9.]+(_rMinPos)?_fixedPull5$/\1/')
        for rd in "$b"/r*/; do
            ls "$rd"/*.png >/dev/null 2>&1 || continue
            r=$(basename "$rd"); mkdir -p "$WEB/$run/$r/$name"; cp -u "$rd"/*.png "$WEB/$run/$r/$name/"
        done
    done
    [ -d "$HERE/$run/rfit_plots" ] && { mkdir -p "$WEB/$run/rfit_plots"; cp -r "$HERE/$run/rfit_plots/." "$WEB/$run/rfit_plots/"; }
done
for t in ${TAG}_median_tables_png ${TAG}_rMinPos_median_tables_png; do
    [ -d "$t" ] && { mkdir -p "$WEB/$t"; cp "$t"/*.png "$WEB/$t/"; }
done
SD=M900_v4_sigbias_cat01_standalone
mkdir -p "$WEB/$SD"
cp $SD/overview_sigbias_truths.png "$WEB/$SD/" 2>/dev/null
for cfg in $SD/cat*_*/; do
    [ -d "$cfg/plots" ] && { mkdir -p "$WEB/$SD/$(basename "$cfg")"; cp "$cfg"/plots/*.png "$WEB/$SD/$(basename "$cfg")/"; }
done
# slides are not copied to the web page
cat > "$WEB/description.txt" <<EOF
M900 v4 resolved: $CAT bias tests on its own single-category card (r_exp = $REXP from the full card;
rMin floor computed for $CAT alone = $FLOOR), and bias-in-significance for cat0/cat1 each on its own card.
EOF
cd "$WEB" && for d in */; do python3 /home/users/jachisma/HH/finalfits/make_plot_webpage.py "${d%/}" > /dev/null; done
python3 /home/users/jachisma/HH/finalfits/make_plot_webpage.py "$WEB" > /dev/null
chmod -R a+rX "$WEB"
echo "=== $(date) published: $(find "$WEB" -name '*.png' | wc -l) plots + slides in $WEB ==="
echo "=== $(date) all $TAG checks finished ==="
