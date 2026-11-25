#!/bin/bash
# M900_v4 resolved: combined card without cat0, cat4 envelope test with the card's OWN window
# (r_inj +/- 13.4375, its own expected limit), r_inj = 0 and 13.4375, plus r_inj = 0 with the rMin floor.
# Does cat1 take over cat0's rMin losses once cat0 is gone?
# Needs M900_v4_noCat0_dropfunc from run_M900_v4_cat01_suite.sh.
# Run detached: setsid nohup ./run_M900_v4_noCat0_ownwin.sh > M900_v4_noCat0_ownwin.log 2>&1 < /dev/null &
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REXP=13.4375
MH=125
WEB=~/public_html/resonantHHfiles/biasTests/M900_resolved_cat01_standalone
source /home/users/jachisma/HH/finalfits/setup_ff.sh /home/users/jachisma/HH/finalfits/CMSSW_14_1_0_pre4 >/dev/null 2>&1 \
    || { echo "[ERROR] CMSSW setup failed"; exit 1; }
cd "$HERE" || exit 1
echo "=== $(date) start (host $(hostname), pid $$) ==="
SRC="$HERE/M900_v4_noCat0_dropfunc"
[ -f "$SRC/bestfit_pdfindices.sh" ] || { echo "[ERROR] no inputs in $SRC"; exit 1; }
run() {  # outdir rvalues extra...
    local OUT="$1" RV="$2"; shift 2
    mkdir -p "$OUT"
    ( cd "$OUT" && "$HERE/run_full_envelope_bias.sh" --ws "$SRC/Datacard.root" --cat cat4Resolved --fit-mode envelope \
          --r-expected $REXP --r-values $RV --fixed-pull 5 --ntoys 1000 --run --parallel --max-jobs 8 \
          --bestfit-ws "$SRC/higgsCombine_initial.MultiDimFit.mH$MH.root" --bestfit-cache "$SRC/bestfit_pdfindices.sh" "$@" \
          > envelope_cat4Resolved.log 2>&1
      echo "=== $(date) $(basename "$OUT") finished (rc=$?) ===" )
}
run "$HERE/M900_v4_noCat0_win13_fullenv" "0,$REXP"
run "$HERE/M900_v4_noCat0_win13_fullenv_rMinPos" "0" --r-min-floor auto
python3 "$HERE/summarize_fit_failures.py" --match _full_envelope_ --md M900_v4_noCat0_ownwin_failures.md \
    "no cat0, own window=M900_v4_noCat0_win13_fullenv" "no cat0, own window, floor=M900_v4_noCat0_win13_fullenv_rMinPos" \
    "no cat0, +/-2.37=M900_v4_noCat0_fullenv" "full card=M900_v4_fullenv" \
    || echo "[ERROR] summarize_fit_failures"
mkdir -p "$WEB"
for run in M900_v4_noCat0_win13_fullenv M900_v4_noCat0_win13_fullenv_rMinPos; do
    for b in "$HERE/$run"/bias_plots_*/; do
        [ -d "$b" ] || continue
        name=$(basename "$b" | sed -E 's/_rInjPm[0-9.]+(_rMinPos)?_fixedPull5$/\1/')
        for rd in "$b"/r*/; do
            ls "$rd"/*.png >/dev/null 2>&1 || continue
            r=$(basename "$rd"); mkdir -p "$WEB/$run/$r/$name"; cp -u "$rd"/*.png "$WEB/$run/$r/$name/"
        done
    done
done
cp M900_v4_noCat0_ownwin_failures.md "$WEB/"
grep -q noCat0_win13 "$WEB/description.txt" 2>/dev/null || echo "noCat0_win13: combined card without cat0, cat4 envelope test, window r_inj +/- $REXP (its own r_exp); _rMinPos = with the rMin floor. Table: M900_v4_noCat0_ownwin_failures.md." >> "$WEB/description.txt"
( cd "$WEB" && for d in */; do python3 /home/users/jachisma/HH/finalfits/make_plot_webpage.py "${d%/}" > /dev/null; done
  python3 /home/users/jachisma/HH/finalfits/make_plot_webpage.py "$WEB" > /dev/null )
echo "=== $(date) no-cat0 own-window checks finished ==="
