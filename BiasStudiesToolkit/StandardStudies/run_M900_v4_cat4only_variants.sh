#!/bin/bash
# M900_v4 resolved, cat4Resolved on its own card, rerun with a POI window sized to
# cat4's OWN sensitivity (its median expected limit, 421.875, from AsymptoticLimits -t -1
# on the cat4-only workspace). The first run (run_M900_v4_cat4only_suite.sh) used the
# full-card r_exp = 2.3672 as the window half-width; cat4 alone is ~180x less sensitive,
# so every toy fit ended at a window edge and no pull was valid.
#
# Two variants, run SEQUENTIALLY (V2 starts after V1 is completely done):
#   V1 <TAG>_win422 : r_inj = 0 and 2.3672 (no floor) + r_inj = 0 with the cat4-only rMin floor,
#                     window r_inj -/+ 421.875
#   V2 <TAG>_rexp422: r_inj = 421.875, window r_inj -/+ 421.875. Its r_inj = 0 runs would be
#                     bit-identical to V1's (same window, seed, toys), so they are shared from V1.
# Tests: envelope / samefit / wrongfit / dropfunc, 1000 toys.
# Then r_fit plots, median tables, one slide deck for everything, and public_html.
# Reuses the inputs in M900_v4_cat4only_dropfunc/ (workspace, data fit, best-fit index).
# Run detached: setsid nohup ./run_M900_v4_cat4only_variants.sh > M900_v4_cat4only_variants.log 2>&1 < /dev/null &
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE=M900_v4_cat4only
CAT=cat4Resolved
REXP_FULL=2.3672
REXP_CAT=421.875
CARDDIR=/home/users/jachisma/HH/finalfits/CMSSW_14_1_0_pre4/src/flashggFinalFit/Combine/Datacard_2016-2025_cats_M900_v4
WEB=~/public_html/resonantHHfiles/biasTests/M900_resolved_cat4only_standalone
WEBURL="https://uaf-4.t2.ucsd.edu/~jachisma/resonantHHfiles/biasTests/M900_resolved_cat4only_standalone/"
MH=125
NOISE='Warning|setattr|return self'

source /home/users/jachisma/HH/finalfits/setup_ff.sh /home/users/jachisma/HH/finalfits/CMSSW_14_1_0_pre4 >/dev/null 2>&1 \
    || { echo "[ERROR] CMSSW setup failed"; exit 1; }
cd "$HERE" || exit 1
SRC="$HERE/${BASE}_dropfunc"; WS="$SRC/Datacard.root"
for f in "$WS" "$SRC/Datacard.txt" "$SRC/higgsCombine_initial.MultiDimFit.mH$MH.root" "$SRC/bestfit_pdfindices.sh" "$SRC/pdfindex.json"; do
    [ -f "$f" ] || { echo "[ERROR] missing $f"; exit 1; }
done
FLOOR=$(python3 "$HERE/zero_density_r.py" "$WS" 2>/dev/null) || { echo "[ERROR] zero_density_r"; exit 1; }
BESTARGS="--bestfit-ws $SRC/higgsCombine_initial.MultiDimFit.mH$MH.root --bestfit-cache $SRC/bestfit_pdfindices.sh"
echo "=== $(date) start (host $(hostname), pid $$): window +/- $REXP_CAT, rMin floor $FLOOR ==="

pulls() {  # dropdir fulldir r-values extra-args...  (4 runners, in the background)
    local DD="$1" FD="$2" RV="$3"; shift 3
    local COMMON="--r-expected $REXP_CAT --r-values $RV --fixed-pull 5 --ntoys 1000 --run --parallel $*"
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

run_variant() {  # tag r-values(no floor) with-floor(yes|no)
    local T="$1" RV="$2" FL="$3"
    echo "=== $(date) $T: r_inj = $RV (no floor)$([ $FL = yes ] && echo " and r_inj = 0 (floor $FLOOR)"), window +/- $REXP_CAT ==="
    pulls "$HERE/${T}_dropfunc" "$HERE/${T}_fullenv" "$RV"
    [ "$FL" = yes ] && pulls "$HERE/${T}_dropfunc_rMinPos" "$HERE/${T}_fullenv_rMinPos" "0" --r-min-floor auto
    wait
    echo "=== $(date) $T toys done ==="
    local RUNS="$HERE/${T}_dropfunc $HERE/${T}_fullenv $HERE/${T}_dropfunc_rMinPos $HERE/${T}_fullenv_rMinPos"
    local d; for d in $RUNS; do [ -d "$d" ] || RUNS="${RUNS/$d/}"; done
    python3 "$HERE/organize_plots_by_r.py" $RUNS
    python3 "$HERE/plot_rfit_distributions.py" $RUNS --floor "$FLOOR" --title-prefix "$CAT own card: " 2>&1 | grep -v -E "$NOISE"
    rm -rf "${T}_median_tables_png" "${T}_rMinPos_median_tables_png"
    python3 "$HERE/make_median_tables.py" --fullenv-dir "${T}_fullenv" --dropfunc-dir "${T}_dropfunc" \
        --label "$CAT own card, window +/-$REXP_CAT" -o "${T}_median_tables.md" --png-dir "${T}_median_tables_png" 2>&1 | grep -v -E "$NOISE"
    [ "$FL" = yes ] && python3 "$HERE/make_median_tables.py" --fullenv-dir "${T}_fullenv_rMinPos" --dropfunc-dir "${T}_dropfunc_rMinPos" \
        --bestfit-cache "$SRC/bestfit_pdfindices.sh" --label "$CAT own card, window +/-$REXP_CAT, rMin floor $FLOOR" \
        -o "${T}_rMinPos_median_tables.md" --png-dir "${T}_rMinPos_median_tables_png" 2>&1 | grep -v -E "$NOISE"
    echo "=== $(date) $T finished ==="
}

# V2's r_inj = 0 runs would be bit-identical to V1's (same window, seed and toys): only r_inj = r_exp_cat4 there
run_variant "${BASE}_win422" "0,$REXP_FULL" yes
run_variant "${BASE}_rexp422" "$REXP_CAT" no

# ---- slides + web ----------------------------------------------------------------
SLIDES="$HERE/${BASE}_slides.pdf"
python3 "$HERE/make_cat4only_slides.py" --cat $CAT --floor "$FLOOR" --fullcard-floor -0.4958 \
    --rexp-full $REXP_FULL --rexp-cat $REXP_CAT --card "$CARDDIR/Datacard_2016-2025_${CAT}.txt" \
    --variant "${BASE}_win422|$REXP_FULL|$REXP_CAT|V1: r_inj = 0, $REXP_FULL; window r_inj ± $REXP_CAT" \
    --variant "${BASE}_rexp422|$REXP_CAT|$REXP_CAT|V2: r_inj = $REXP_CAT (r_inj = 0 shared with V1); window r_inj ± $REXP_CAT" \
    --old-tag "$BASE" --sig-dir M900_v4_sigbias_cat01_standalone --web "$WEBURL" -o "$SLIDES" 2>&1 | grep -v -E "$NOISE"

mkdir -p "$WEB"
# the first, window +/- 2.3672 run is kept but moved under its own folder
mkdir -p "$WEB/window_pm2.3672_uninformative"
for d in ${BASE}_dropfunc ${BASE}_dropfunc_rMinPos ${BASE}_fullenv ${BASE}_fullenv_rMinPos ${BASE}_median_tables_png ${BASE}_rMinPos_median_tables_png; do
    [ -d "$WEB/$d" ] && { rm -rf "$WEB/window_pm2.3672_uninformative/$d"; mv "$WEB/$d" "$WEB/window_pm2.3672_uninformative/"; }
done
for T in ${BASE}_win422 ${BASE}_rexp422; do
    for run in ${T}_dropfunc ${T}_dropfunc_rMinPos ${T}_fullenv ${T}_fullenv_rMinPos; do
        for b in "$HERE/$run"/bias_plots_*/; do
            [ -d "$b" ] || continue
            name=$(basename "$b" | sed -E 's/_rInjPm[0-9.]+(_rMinPos)?_fixedPull5$/\1/')
            for rd in "$b"/r*/; do
                ls "$rd"/*.png >/dev/null 2>&1 || continue
                r=$(basename "$rd"); mkdir -p "$WEB/$T/$run/$r/$name"; cp -u "$rd"/*.png "$WEB/$T/$run/$r/$name/"
            done
        done
        [ -d "$HERE/$run/rfit_plots" ] && { mkdir -p "$WEB/$T/$run/rfit_plots"; cp -r "$HERE/$run/rfit_plots/." "$WEB/$T/$run/rfit_plots/"; }
    done
    for t in ${T}_median_tables_png ${T}_rMinPos_median_tables_png; do
        [ -d "$t" ] && { mkdir -p "$WEB/$T/$t"; cp "$t"/*.png "$WEB/$T/$t/"; }
    done
done
rm -f "$WEB/${BASE}_slides.pdf"  # slides live in the claude.ai deck, not on the web page
cat > "$WEB/description.txt" <<EOF
M900 v4 resolved, $CAT on its own single-category card. Expected limit for cat4 alone: r < $REXP_CAT
(full card: $REXP_FULL). rMin floor computed for $CAT alone: $FLOOR.
${BASE}_win422: r_inj = 0, $REXP_FULL with window r_inj +/- $REXP_CAT.
${BASE}_rexp422: r_inj = 0, $REXP_CAT with window r_inj +/- $REXP_CAT.
window_pm2.3672_uninformative: first run with window +/- $REXP_FULL (every toy at a window edge, no valid pulls).
M900_v4_sigbias_cat01_standalone: bias in significance for cat0/cat1, each on its own card.
EOF
cd "$WEB" && for d in */; do python3 /home/users/jachisma/HH/finalfits/make_plot_webpage.py "${d%/}" > /dev/null; done
python3 /home/users/jachisma/HH/finalfits/make_plot_webpage.py "$WEB" > /dev/null
chmod -R a+rX "$WEB"
echo "=== $(date) published: $(find "$WEB" -name '*.png' | wc -l) plots + slides in $WEB ==="
echo "=== $(date) all cat4-only variants finished ==="
