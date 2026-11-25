#!/bin/bash
# M900_v4 resolved: which category drives the combined-card r_inj = 0 failures?
#  1. cat0Resolved and cat1Resolved each on its own card (single-function envelopes, bern1 only, so
#     only the envelope test applies), window r_inj -/+ that card's own r_exp, 1000 toys:
#       r_inj = 0 and r_exp, no floor;  r_inj = 0 with the rMin floor computed for that card
#  2. The combined card with cat0 removed, and with cat1 removed: exactly the combined-card cat4
#     envelope test (window r_inj -/+ 2.3672, r_inj = 0 and 2.3672), to compare with M900_v4_fullenv
#  3. Table of failed / edge / in-plot toys and pdf evaluation errors per category; plots to public_html
# Run detached: setsid nohup ./run_M900_v4_cat01_suite.sh > M900_v4_cat01_suite.log 2>&1 < /dev/null &
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CARDDIR=/home/users/jachisma/HH/finalfits/CMSSW_14_1_0_pre4/src/flashggFinalFit/Combine/Datacard_2016-2025_cats_M900_v4
REXP_FULL=2.3672
REXP_CAT0=2.4688
REXP_CAT1=15.4375
WEB=~/public_html/resonantHHfiles/biasTests/M900_resolved_cat01_standalone
MH=125
NOISE='Warning|setattr|return self'

source /home/users/jachisma/HH/finalfits/setup_ff.sh /home/users/jachisma/HH/finalfits/CMSSW_14_1_0_pre4 >/dev/null 2>&1 \
    || { echo "[ERROR] CMSSW setup failed"; exit 1; }
cd "$HERE" || exit 1
echo "=== $(date) start (host $(hostname), pid $$) ==="

# ---- reduced combined cards (absolute shape paths) ----
CARDS="$HERE/M900_v4_cat01_cards"; mkdir -p "$CARDS"
mk_card() {  # out cats...
    local out="$1"; shift
    local args=""; for c in "$@"; do args+=" $c=Datacard_2016-2025_$c.txt"; done
    ( cd "$CARDDIR" && combineCards.py $args ) | sed -E "s#(^shapes +[^ ]+ +[^ ]+ +)\./#\1$CARDDIR/#" > "$out"
    grep -q '^shapes' "$out" || { echo "[ERROR] combineCards $out"; exit 1; }
}
mk_card "$CARDS/Datacard_noCat0.txt" cat1Resolved cat2Resolved cat3Resolved cat4Resolved
mk_card "$CARDS/Datacard_noCat1.txt" cat0Resolved cat2Resolved cat3Resolved cat4Resolved

# ---- inputs (workspace, fit to data, best-fit indices) for the four cards ----
prep() {  # tag card
    [ -f "$HERE/$1_dropfunc/bestfit_pdfindices.sh" ] || "$HERE/prep_resonant_inputs.sh" "$1" "$2" > "$HERE/$1_prep.log" 2>&1 \
        || { echo "[ERROR] prep $1 (see $1_prep.log)"; return 1; }
    python3 "$HERE/list_envelopes.py" "$HERE/$1_dropfunc/Datacard.root" > "$HERE/$1_dropfunc/envelopes.txt"
    echo "=== $(date) inputs $1 ready: $(cat "$HERE/$1_dropfunc/pdfindex.json")"
}
prep M900_v4_cat0only "$CARDDIR/Datacard_2016-2025_cat0Resolved.txt" &
prep M900_v4_cat1only "$CARDDIR/Datacard_2016-2025_cat1Resolved.txt" &
prep M900_v4_noCat0 "$CARDS/Datacard_noCat0.txt" &
prep M900_v4_noCat1 "$CARDS/Datacard_noCat1.txt" &
wait
for t in M900_v4_cat0only M900_v4_cat1only M900_v4_noCat0 M900_v4_noCat1; do
    [ -f "$HERE/${t}_dropfunc/bestfit_pdfindices.sh" ] || { echo "[ERROR] no inputs for $t"; exit 1; }
done

envtest() {  # tag cat outdir rexp rvalues extra...
    local T="$1" C="$2" OUT="$3" X="$4" RV="$5"; shift 5
    local SRC="$HERE/${T}_dropfunc"
    mkdir -p "$OUT"
    ( cd "$OUT" && "$HERE/run_full_envelope_bias.sh" --ws "$SRC/Datacard.root" --cat $C --fit-mode envelope \
          --r-expected $X --r-values $RV --fixed-pull 5 --ntoys 1000 --run --parallel --max-jobs 8 \
          --bestfit-ws "$SRC/higgsCombine_initial.MultiDimFit.mH$MH.root" --bestfit-cache "$SRC/bestfit_pdfindices.sh" "$@" \
          > "envelope_$C.log" 2>&1
      echo "=== $(date) $(basename "$OUT") envelope $C finished (rc=$?) ===" ) &
}
echo "=== $(date) launching toys ==="
envtest M900_v4_cat0only cat0Resolved "$HERE/M900_v4_cat0only_fullenv" $REXP_CAT0 "0,$REXP_CAT0"
envtest M900_v4_cat0only cat0Resolved "$HERE/M900_v4_cat0only_fullenv_rMinPos" $REXP_CAT0 "0" --r-min-floor auto
envtest M900_v4_cat1only cat1Resolved "$HERE/M900_v4_cat1only_fullenv" $REXP_CAT1 "0,$REXP_CAT1"
envtest M900_v4_cat1only cat1Resolved "$HERE/M900_v4_cat1only_fullenv_rMinPos" $REXP_CAT1 "0" --r-min-floor auto
envtest M900_v4_noCat0 cat4Resolved "$HERE/M900_v4_noCat0_fullenv" $REXP_FULL "0,$REXP_FULL"
envtest M900_v4_noCat1 cat4Resolved "$HERE/M900_v4_noCat1_fullenv" $REXP_FULL "0,$REXP_FULL"
wait
echo "=== $(date) toys done ==="

# ---- tables, plots, web ----
RUNS="M900_v4_cat0only_fullenv M900_v4_cat0only_fullenv_rMinPos M900_v4_cat1only_fullenv M900_v4_cat1only_fullenv_rMinPos M900_v4_noCat0_fullenv M900_v4_noCat1_fullenv"
python3 "$HERE/organize_plots_by_r.py" $RUNS
python3 "$HERE/summarize_fit_failures.py" --match _full_envelope_ --md M900_v4_cat01_failures.md \
    "full card=M900_v4_fullenv" "no cat0=M900_v4_noCat0_fullenv" "no cat1=M900_v4_noCat1_fullenv" \
    "cat0 only=M900_v4_cat0only_fullenv" "cat0 only, floor=M900_v4_cat0only_fullenv_rMinPos" \
    "cat1 only=M900_v4_cat1only_fullenv" "cat1 only, floor=M900_v4_cat1only_fullenv_rMinPos" 2>&1 | grep -v -E "$NOISE"
python3 - <<'EOF' >> M900_v4_cat01_failures.md
print("\n(full card / no cat0 / no cat1 rows: cat4 envelope test only; full card = M900_v4_fullenv, the original combined run)")
EOF
mkdir -p "$WEB"
for run in $RUNS; do
    for b in "$HERE/$run"/bias_plots_*/; do
        [ -d "$b" ] || continue
        name=$(basename "$b" | sed -E 's/_rInjPm[0-9.]+(_rMinPos)?_fixedPull5$/\1/')
        for rd in "$b"/r*/; do
            ls "$rd"/*.png >/dev/null 2>&1 || continue
            r=$(basename "$rd"); mkdir -p "$WEB/$run/$r/$name"; cp -u "$rd"/*.png "$WEB/$run/$r/$name/"
        done
    done
done
cp M900_v4_cat01_failures.md "$WEB/"
cat > "$WEB/description.txt" <<EOF
M900 v4 resolved: which category drives the combined-card r_inj = 0 failures?
cat0only / cat1only: each category on its own card, window r_inj +/- own r_exp (cat0 $REXP_CAT0, cat1 $REXP_CAT1).
noCat0 / noCat1: combined card without cat0 / cat1, cat4 envelope test, window r_inj +/- $REXP_FULL (as the original combined run).
Table: M900_v4_cat01_failures.md. Built $(date).
EOF
cd "$WEB" && for d in */; do python3 /home/users/jachisma/HH/finalfits/make_plot_webpage.py "${d%/}" > /dev/null; done
python3 /home/users/jachisma/HH/finalfits/make_plot_webpage.py "$WEB" > /dev/null
chmod -R a+rX "$WEB"
echo "=== $(date) all cat0/cat1 checks finished ==="
