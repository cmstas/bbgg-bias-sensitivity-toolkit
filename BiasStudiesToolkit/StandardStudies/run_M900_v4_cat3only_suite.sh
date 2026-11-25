#!/bin/bash
# M900_v4 resolved, cat3Resolved on its own card, the same recipe as cat4 (run_M900_v4_cat4only_variants.sh):
#   window r_inj -/+ cat3's own median expected limit (AsymptoticLimits -t -1 on the cat3-only workspace)
#   V1 <TAG>_win : r_inj = 0 and 2.3672 (no floor) + r_inj = 0 with the cat3-only rMin floor
#   V2 <TAG>_rexp: r_inj = cat3's r_exp (its r_inj = 0 would repeat V1's)
#   tests envelope / samefit / wrongfit / dropfunc, 1000 toys; V1 then V2, sequentially.
# Waits for run_M900_v4_cat01_suite.sh to finish first.
# Run detached: setsid nohup ./run_M900_v4_cat3only_suite.sh > M900_v4_cat3only_suite.log 2>&1 < /dev/null &
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE=M900_v4_cat3only
CAT=cat3Resolved
REXP_FULL=2.3672
CARDDIR=/home/users/jachisma/HH/finalfits/CMSSW_14_1_0_pre4/src/flashggFinalFit/Combine/Datacard_2016-2025_cats_M900_v4
WEB=~/public_html/resonantHHfiles/biasTests/M900_resolved_cat3only_standalone
MH=125
NOISE='Warning|setattr|return self'

cd "$HERE" || exit 1
echo "=== $(date) waiting for the cat0/cat1 suite ==="
until grep -q 'all cat0/cat1 checks finished' M900_v4_cat01_suite.log 2>/dev/null; do sleep 60; done
source /home/users/jachisma/HH/finalfits/setup_ff.sh /home/users/jachisma/HH/finalfits/CMSSW_14_1_0_pre4 >/dev/null 2>&1 \
    || { echo "[ERROR] CMSSW setup failed"; exit 1; }
cd "$HERE" || exit 1
echo "=== $(date) start (host $(hostname), pid $$) ==="

SRC="$HERE/${BASE}_dropfunc"; WS="$SRC/Datacard.root"
[ -f "$SRC/bestfit_pdfindices.sh" ] || "$HERE/prep_resonant_inputs.sh" "$BASE" "$CARDDIR/Datacard_2016-2025_${CAT}.txt" \
    || { echo "[ERROR] prep"; exit 1; }
python3 "$HERE/list_envelopes.py" "$WS" > "$SRC/envelopes.txt"
mkdir -p "$SRC/explimit"
( cd "$SRC/explimit" && combine -M AsymptoticLimits -d "$WS" -m $MH -t -1 --run blind -n _${CAT}exp > lim.log 2>&1 )
REXP_CAT=$(awk '/Expected 50.0%/{print $NF}' "$SRC/explimit/lim.log")
[ -n "$REXP_CAT" ] || { echo "[ERROR] no expected limit"; exit 1; }
FLOOR=$(python3 "$HERE/zero_density_r.py" "$WS" 2> "$SRC/zero_density_r.log") || { echo "[ERROR] zero_density_r"; exit 1; }
echo "    envelope: $(awk '{printf "%s(%s) ", $2, $3}' "$SRC/envelopes.txt")  best: $(cat "$SRC/pdfindex.json")"
echo "    r_exp($CAT alone) = $REXP_CAT; rMin floor = $FLOOR ($(tr '\n' ' ' < "$SRC/zero_density_r.log"))"
echo "$REXP_CAT $FLOOR" > "$SRC/rexp_floor.txt"
BESTARGS="--bestfit-ws $SRC/higgsCombine_initial.MultiDimFit.mH$MH.root --bestfit-cache $SRC/bestfit_pdfindices.sh"
# build the dropped-function workspaces once (dry run), so the parallel dropfunc runners don't race on them
( cd "$SRC" && "$HERE/run_dropfunc_envelope_bias.sh" --ws "$WS" --datacard "$SRC/Datacard.txt" --cat $CAT \
      --r-expected $REXP_CAT $BESTARGS > dropfunc_build.log 2>&1 ) || { echo "[ERROR] dropfunc workspace build"; exit 1; }
ls "$SRC"/Datacard_${CAT}_drop_*.root > /dev/null 2>&1 || { echo "[ERROR] no dropfunc workspaces built"; exit 1; }

pulls() {  # dropdir fulldir r-values extra...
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
run_variant() {  # tag r-values with-floor(yes|no)
    local T="$1" RV="$2" FL="$3"
    echo "=== $(date) $T: r_inj = $RV (no floor)$([ $FL = yes ] && echo " and r_inj = 0 (floor $FLOOR)"), window +/- $REXP_CAT ==="
    pulls "$HERE/${T}_dropfunc" "$HERE/${T}_fullenv" "$RV"
    [ "$FL" = yes ] && pulls "$HERE/${T}_dropfunc_rMinPos" "$HERE/${T}_fullenv_rMinPos" "0" --r-min-floor auto
    wait
    local RUNS="" d
    for d in "$HERE/${T}_dropfunc" "$HERE/${T}_fullenv" "$HERE/${T}_dropfunc_rMinPos" "$HERE/${T}_fullenv_rMinPos"; do
        [ -d "$d" ] && RUNS+=" $d"
    done
    python3 "$HERE/organize_plots_by_r.py" $RUNS
    python3 "$HERE/plot_rfit_distributions.py" $RUNS --floor "$FLOOR" --title-prefix "$CAT own card: " 2>&1 | grep -v -E "$NOISE"
    rm -rf "${T}_median_tables_png" "${T}_rMinPos_median_tables_png"
    python3 "$HERE/make_median_tables.py" --fullenv-dir "${T}_fullenv" --dropfunc-dir "${T}_dropfunc" \
        --bestfit-cache "$SRC/bestfit_pdfindices.sh" --label "$CAT own card, window +/-$REXP_CAT" \
        -o "${T}_median_tables.md" --png-dir "${T}_median_tables_png" 2>&1 | grep -v -E "$NOISE"
    [ "$FL" = yes ] && python3 "$HERE/make_median_tables.py" --fullenv-dir "${T}_fullenv_rMinPos" --dropfunc-dir "${T}_dropfunc_rMinPos" \
        --bestfit-cache "$SRC/bestfit_pdfindices.sh" --label "$CAT own card, window +/-$REXP_CAT, rMin floor $FLOOR" \
        -o "${T}_rMinPos_median_tables.md" --png-dir "${T}_rMinPos_median_tables_png" 2>&1 | grep -v -E "$NOISE"
    echo "=== $(date) $T finished ==="
}
run_variant "${BASE}_win" "0,$REXP_FULL" yes
run_variant "${BASE}_rexp" "$REXP_CAT" no

python3 "$HERE/summarize_fit_failures.py" --match $CAT --md ${BASE}_failures.md \
    "full card=M900_v4_fullenv" "full card dropfunc=M900_v4_dropfunc" \
    "V1=${BASE}_win_fullenv" "V1 dropfunc=${BASE}_win_dropfunc" "V1 floor=${BASE}_win_fullenv_rMinPos" \
    "V1 floor dropfunc=${BASE}_win_dropfunc_rMinPos" "V2=${BASE}_rexp_fullenv" "V2 dropfunc=${BASE}_rexp_dropfunc" \
    > /dev/null 2>&1

mkdir -p "$WEB"
for T in ${BASE}_win ${BASE}_rexp; do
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
cp ${BASE}_failures.md "$WEB/" 2>/dev/null
cat > "$WEB/description.txt" <<EOF
M900 v4 resolved, $CAT on its own single-category card. Expected limit for $CAT alone: r < $REXP_CAT
(full card: $REXP_FULL). rMin floor computed for $CAT alone: $FLOOR.
${BASE}_win: r_inj = 0, $REXP_FULL with window r_inj +/- $REXP_CAT (r_inj = 0 also with the floor).
${BASE}_rexp: r_inj = $REXP_CAT with window r_inj +/- $REXP_CAT.
Fit failures vs the full card: ${BASE}_failures.md. Built $(date).
EOF
cd "$WEB" && for d in */; do python3 /home/users/jachisma/HH/finalfits/make_plot_webpage.py "${d%/}" > /dev/null; done
python3 /home/users/jachisma/HH/finalfits/make_plot_webpage.py "$WEB" > /dev/null
chmod -R a+rX "$WEB"
echo "=== $(date) all $CAT checks finished ==="
