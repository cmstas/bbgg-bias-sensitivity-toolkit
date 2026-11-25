# Walkthrough: bias tests on one resonant card (M900 v4 resolved)

Step-by-step recipe for the pull-bias and significance-bias tests in
[`StandardStudies/`](StandardStudies/README.md), run on a single datacard, using the
M900 v4 resolved analysis as the worked example. Every command below is what the
driver scripts in `StandardStudies/` run; the last section lists those drivers if you
want to run a whole study in one go.

The same recipe works for any card: the full combined card, a single category
(`Datacard_2016-2025_cat4Resolved.txt`), or a combination with categories removed.
Two worked cases run through every step:

- **Full combined card** (`TAG=M900_v4`, `Datacard_2016-2025_allcats.txt`): every
  category is tested in turn, window ±2.3672 (steps 1–5, 4b, 6b and 6c).
- **cat4 alone** (`TAG=M900_v4_cat4only`, `Datacard_2016-2025_cat4Resolved.txt`):
  window ±421.875 (steps 1–6).

Step 8 lists reference numbers to check a rerun against. Seeds are fixed (123456 for
the pull toys, listed per job for the significance toys), so a rerun with the same
inputs should reproduce them to within a toy or two.

## 0. Environment and inputs

```bash
source /path/to/setup_ff.sh /path/to/CMSSW_14_1_0_pre4      # cmsenv: combine, text2workspace.py
cd BiasStudiesToolkit/StandardStudies
CARDDIR=/path/to/flashggFinalFit/Combine/Datacard_2016-2025_cats_M900_v4
```

`$CARDDIR` holds the full card (`Datacard_2016-2025_allcats.txt`) and one card per
category (`Datacard_2016-2025_cat{0..4}Resolved.txt`). Shape paths in the cards are
relative (`./../Models_M900_v4/...`); step 1 rewrites them as absolute paths.

### Other cards tested with the same toolkit

All under `/home/users/jachisma/HH/finalfits/CMSSW_14_1_0_pre4/src/flashggFinalFit/Combine/`.
Each directory has `Datacard_2016-2025_allcats.txt` plus one card per category; the
full-card tests used the `allcats` card, so the window X is the full card's
expected limit. Outputs are in `StandardStudies/<TAG>_*`.

| Study (TAG) | Card directory | Categories, envelopes (best fit on data) | X (full card) | Floor | Driver |
|---|---|---|---|---|---|
| M900 resolved (`M900_v4`) | `Datacard_2016-2025_cats_M900_v4/` | cat0, cat1Resolved: bern1 only; cat2, cat3Resolved: bern1/exp1/pow1/lau1 (best bern1); cat4Resolved: same four (best pow1) | 2.3672 | −0.4958 | originally the `run_M900_v4_res_*.sh` scripts; `run_resonant_bias_suite.sh` repeats them with the same settings |
| M900 boosted (`M900_boosted_v2`) | `Datacard_2016-2025_cats_M900_boosted_v2/` | cat0, cat1Boosted: bern1 only; cat2Boosted: bern1/exp1/pow1/lau1 (best bern1) | 0.9102 | −0.2181 | `run_resonant_bias_suite.sh` |
| M2000 boosted (`M2000_boosted`) | `Datacard_2016-2025_cats_M2000_boosted/` | cat0–cat2Boosted: bern1 only (envelope and significance tests only) | 11.9062 | −1.5693 | `run_resonant_bias_suite.sh` |
| M500 resolved (`M500_v7_res`) | `Datacard_2016-2025_cats_M500_v7/` | cat0, cat1: bern1/exp1/pow1/lau1 (best lau1, exp1); cat2: + bern2 (best bern2); cat3: + bern3 (best lau1); cat4: + bern3, exp3 (best exp3) | 0.1982 | −0.1248 | `run_resonant_bias_suite_small.sh` (r_inj = 0 with floor), then `run_resonant_bias_suite_rexp.sh` (r_inj = r_exp); no significance tests |

The full-card driver takes the tag, the card, the full card's X and a plot title, for example:

```bash
COMBINE=/home/users/jachisma/HH/finalfits/CMSSW_14_1_0_pre4/src/flashggFinalFit/Combine
./prep_resonant_inputs.sh M900_boosted_v2 $COMBINE/Datacard_2016-2025_cats_M900_boosted_v2/Datacard_2016-2025_allcats.txt
nohup ./run_resonant_bias_suite.sh M900_boosted_v2 \
    $COMBINE/Datacard_2016-2025_cats_M900_boosted_v2/Datacard_2016-2025_allcats.txt 0.9102 "M900 boosted" \
    > M900_boosted_v2_suite.log 2>&1 &
```

The M500 fits take about 30 s per toy, so its reduced drivers run at most 40 combine
processes at a time and skip the r_inj = 0 run without the floor.

## 1. Prepare the card: workspace, fit to data, best-fit functions

```bash
# full combined card
TAG=M900_v4;          CARD=$CARDDIR/Datacard_2016-2025_allcats.txt
# or cat4 alone
TAG=M900_v4_cat4only; CARD=$CARDDIR/Datacard_2016-2025_cat4Resolved.txt

./prep_resonant_inputs.sh $TAG $CARD
python3 list_envelopes.py ${TAG}_dropfunc/Datacard.root > ${TAG}_dropfunc/envelopes.txt
```

This creates `${TAG}_dropfunc/` with:

| File | What it is |
|---|---|
| `Datacard.txt`, `Datacard.root` | card with absolute shape paths, and its `text2workspace.py -m 125` workspace |
| `higgsCombine_initial.MultiDimFit.mH125.root` | fit to data with every envelope floating (`RunBiasInSignificance.py --mode setup`) |
| `pdfindex.json`, `bestfit_pdfindices.sh` | best-fit function of each category on data |
| `envelopes.txt` | one line per function: `category function index` |

For M900 cat4: envelope bern1(0), exp1(1), pow1(2), lau1(3); best fit on data pow1.

To test a combination with a category removed, build the card first and pass it to
the same script:

```bash
( cd $CARDDIR && combineCards.py cat1Resolved=Datacard_2016-2025_cat1Resolved.txt \
      cat2Resolved=Datacard_2016-2025_cat2Resolved.txt cat3Resolved=Datacard_2016-2025_cat3Resolved.txt \
      cat4Resolved=Datacard_2016-2025_cat4Resolved.txt ) \
  | sed -E "s#(^shapes +[^ ]+ +[^ ]+ +)\./#\1$CARDDIR/#" > Datacard_noCat0.txt
./prep_resonant_inputs.sh M900_v4_noCat0 Datacard_noCat0.txt
```

## 2. Choose the fit window from THIS card’s expected limit

Every toy is generated and fitted with r in `[r_inj − X, r_inj + X]`, where X is the
median expected limit of the card being tested:

```bash
combine -M AsymptoticLimits -d ${TAG}_dropfunc/Datacard.root -m 125 -t -1 --run blind
```

| Card (M900 v4 resolved) | median expected limit X |
|---|---|
| full combined card | 2.3672 |
| full card without cat0 | 13.4375 |
| cat0Resolved alone | 2.4688 |
| cat1Resolved alone | 15.4375 |
| cat3Resolved alone | 88.0 |
| cat4Resolved alone | 421.875 |


**Use the card’s own X.** Reusing the full-card 2.3672 on the cat4-only card put every
toy at a window edge (σ_r ≈ 180 there): no ±1σ crossing is found, σ_r = 0 and no pull
is valid. With X = 421.875 the window is about ±2.4σ_r and only 2–4% of toys reach an edge.

## 3. Compute the rMin floor (for the r_inj = 0 runs)

```bash
python3 zero_density_r.py ${TAG}_dropfunc/Datacard.root      # stdout: the floor; stderr: per category
```

For each category, the s+b density is the expected events per GeV of m_γγ,
n(x) = r·s(x) + b(x). Here s is the xhh signal at r = 1. b is everything else: the
continuum function plus single-H and non-resonant HH. Both are evaluated at the
workspace’s nominal (pre-fit) values. The density reaches zero at r = −b(x)/s(x), and
the least negative such r is at the signal peak. Below it the model predicts negative
events, and RooFit throws `logEvalError`s. The floor is 0.9 × the least negative value
over the categories in the workspace. It is applied as `rMin = max(r_inj − X, floor)`,
never above r_inj.

| Category | zero-density r | Floor when this category sets it |
|---|---|---|
| cat0Resolved | −0.551 | −0.4958 (sets the full-card floor) |
| cat1Resolved | −3.70 | −3.329 (cat1 alone; also the full card without cat0) |
| cat2Resolved | −14.1 | |
| cat3Resolved | −71.4 | −64.2703 |
| cat4Resolved | −460 | −414.03 |

`--r-min-floor auto` runs this script on the workspace itself, so you only need the
number for the `plot_rfit_distributions.py --floor` argument in step 5.

## 4. Pull tests

Run each runner from the directory its outputs should go to. Each one generates
1000 toys per combination (seed 123456, `--seed` to change it) and fits them with
FitDiagnostics `--robustFit 1`. `--fixed-pull 5` also reports a median with bad toys
counted at ±5, as `submitBiasTests.py` does. Without `--r-values`, the injections are
0 and X.

The function below runs all four tests for one category into a pair of output
directories. Extra arguments go to every runner:

```bash
H=$PWD                       # StandardStudies/
SRC=$H/${TAG}_dropfunc
BEST="--bestfit-ws $SRC/higgsCombine_initial.MultiDimFit.mH125.root --bestfit-cache $SRC/bestfit_pdfindices.sh"

pulls() {  # CAT X FULLDIR DROPDIR extra...
  local CAT=$1 X=$2 FULL=$3 DROP=$4; shift 4
  local COMMON="--r-expected $X --fixed-pull 5 --ntoys 1000 --run --parallel $*"
  mkdir -p $FULL $DROP
  # envelope / samefit / wrongfit: perturb only $CAT, everything else at its best fit
  for mode in envelope samefit wrongfit; do
    ( cd $FULL && $H/run_full_envelope_bias.sh --ws $SRC/Datacard.root --cat $CAT --fit-mode $mode \
        $COMMON --max-jobs 12 $BEST > fullenv_${mode}_$CAT.log 2>&1 ) &
  done
  # dropfunc: truth function removed from the fit envelope (builds one workspace per function)
  ( cd $DROP && $H/run_dropfunc_envelope_bias.sh --ws $SRC/Datacard.root --datacard $SRC/Datacard.txt \
      --cat $CAT $COMMON $BEST > dropfunc_$CAT.log 2>&1 ) &
  wait
}

# cat4 alone, window +/-421.875
X=421.875
pulls cat4Resolved $X $H/${TAG}_win_fullenv $H/${TAG}_win_dropfunc --r-values 0,2.3672             # V1
pulls cat4Resolved $X $H/${TAG}_win_fullenv_rMinPos $H/${TAG}_win_dropfunc_rMinPos \
      --r-values 0 --r-min-floor auto                                                              # V1, floor
pulls cat4Resolved $X $H/${TAG}_rexp_fullenv $H/${TAG}_rexp_dropfunc --r-values $X                 # V2
```

For a single-function category, call only the `envelope` mode (see the notes below).
Before running dropfunc for the same card in parallel directories, build its
workspaces once with a dry run (the same dropfunc command without `--run`).

| Test | Truth generated | Fit |
|---|---|---|
| `envelope` | each function i | full envelope floating |
| `samefit` | each function i | cat frozen to i |
| `wrongfit` | each function i | cat frozen to each k ≠ i |
| `dropfunc` | each function i | envelope with i removed |

Notes:

- **Single-function envelopes** (cat0, cat1 for M900) only get `envelope`: there is
  nothing to swap or drop.
- **dropfunc workspaces** are built next to `--datacard` on the first call and reused
  after that. When several dropfunc runners share one card, build them once first, with
  the same command minus `--run` (a dry run). Otherwise the runners race on the same file.
- **Injections used for M900 cat4:** V1 = r_inj 0 and 2.3672 (the full-card r_exp),
  plus r_inj 0 with the floor. V2 = r_inj 421.875 (cat4’s own r_exp). V2’s r_inj = 0
  would repeat V1’s exactly (same window, toys and seed), so it is not rerun.

### 4b. Full combined card

Same `pulls` function, with `TAG=M900_v4` and the full card's X. Each category is
perturbed in turn while the others stay at their best fit. Multi-function categories
get all four tests; single-function ones (cat0, cat1) only the envelope test. The
outputs `M900_v4_fullenv` and `M900_v4_dropfunc` are the full-card baseline that the
per-category studies compare against.

```bash
TAG=M900_v4; H=$PWD; SRC=$H/${TAG}_dropfunc
BEST="--bestfit-ws $SRC/higgsCombine_initial.MultiDimFit.mH125.root --bestfit-cache $SRC/bestfit_pdfindices.sh"
X=2.3672

env_only() {  # CAT FULLDIR extra...   envelope test only, for single-function categories
  local CAT=$1 FULL=$2; shift 2; mkdir -p $FULL
  ( cd $FULL && $H/run_full_envelope_bias.sh --ws $SRC/Datacard.root --cat $CAT --fit-mode envelope \
      --r-expected $X --fixed-pull 5 --ntoys 1000 --run --parallel --max-jobs 8 $BEST "$@" \
      > fullenv_envelope_$CAT.log 2>&1 )
}

# r_inj = 0 and 2.3672, no floor
for CAT in cat2Resolved cat3Resolved cat4Resolved; do pulls $CAT $X $H/${TAG}_fullenv $SRC; done
for CAT in cat0Resolved cat1Resolved; do env_only $CAT $H/${TAG}_fullenv; done

# r_inj = 0 with the floor (-0.4958, set by cat0)
for CAT in cat2Resolved cat3Resolved cat4Resolved; do
  pulls $CAT $X $H/${TAG}_fullenv_rMinPos $H/${TAG}_dropfunc_rMinPos --r-values 0 --r-min-floor auto
done
for CAT in cat0Resolved cat1Resolved; do env_only $CAT $H/${TAG}_fullenv_rMinPos --r-values 0 --r-min-floor auto; done
```

The loops run one category at a time. `run_resonant_bias_suite.sh` (step 7) runs the
same tests with every category in parallel, plus step 6b and the tables.

## 5. Post-processing

```bash
# one (fullenv, dropfunc) pair at a time; repeat for _rMinPos and the other injections.
# Directory names as in step 4 (cat4 alone, V1); for the full card use M900_v4_fullenv and M900_v4_dropfunc.
FULL=${TAG}_win_fullenv; DROP=${TAG}_win_dropfunc
python3 organize_plots_by_r.py $DROP $FULL                    # pull plots -> bias_plots_*/r<value>/
python3 plot_rfit_distributions.py $DROP $FULL                # r_fit itself -> rfit_plots/
python3 plot_rfit_distributions.py ${FULL}_rMinPos ${DROP}_rMinPos --floor -414.031   # floor runs: pass the floor
python3 make_median_tables.py --fullenv-dir $FULL --dropfunc-dir $DROP \
    --bestfit-cache ${TAG}_dropfunc/bestfit_pdfindices.sh --label "cat4 own card, window +/-$X" \
    -o ${FULL%_fullenv}_median_tables.md --png-dir ${FULL%_fullenv}_median_tables_png
python3 summarize_fit_failures.py "cat4 alone=$FULL" "cat4 alone, floor=${FULL}_rMinPos" \
    "full card=M900_v4_fullenv" --match cat4Resolved --md failures.md
```

- `make_median_tables.py`: table of truth × fit median pulls (|median| ≥ 0.2
  highlighted). Without `--bestfit-cache` the title says “best fit: ?”.
- `summarize_fit_failures.py`: for each combination, the failed fits, toys at rMin and
  rMax, toys in the pull plot, the median pull, and the pdf evaluation errors per category
  read from the fit log. This shows which category drives failed fits.
- Every combination also has `pull_summary.json` in its `bias_plots_*` directory.

How to read the numbers:

- Toys at an edge, or with a missing error, are left out of the pull histogram but
  enter `median_pull_fixed` at ±5. Edge toys are expected when the window is only
  ~2σ_r wide.
- A large wrongfit or dropfunc median between two function families shows a shape
  difference, not a fit problem. For M900 cat4, bern1 (a straight line) against
  exp1/pow1/lau1 (curved) gives 0.2–0.34. You can confirm it with a background-only
  Asimov fit (no fluctuations): generate with `-t -1 --expectSignal 0` at the truth
  index, fit with MultiDimFit at the frozen fit index. r̂/σ_r then reproduces the toy
  median to about 0.04.

## 6. Bias in significance (per category, on its own card)

For each category c and each function f in its envelope (index i):

```bash
OUT=$PWD/M900_v4_sigbias_cat01_standalone; c=cat0Resolved; f=bern1; i=0     # one configuration
mkdir -p $OUT/ws $OUT/${c}_$f/jobs
P=pdfindex_hgg_${c}_13TeV
XRTD="--X-rtd MINIMIZER_freezeDisassociatedParams --X-rtd MINIMIZER_multiMin_hideConstants --X-rtd MINIMIZER_multiMin_maskConstraints --X-rtd MINIMIZER_multiMin_maskChannels=2"
( cd $CARDDIR && text2workspace.py Datacard_2016-2025_$c.txt -m 125 -o $OUT/ws/$c.root )

# initial fit to data with the truth function frozen, then a copy with every pdfindex floating
cd $OUT/${c}_$f
combine -m 125 -d ../ws/$c.root -M MultiDimFit --cminDefaultMinimizerStrategy 0 \
    --setParameters MH=125,r=0,$P=$i --freezeParameters MH,r,$P -P lumi_13TeV_corr_151617 \
    -n _initial --saveWorkspace --saveSpecifiedIndex $P $XRTD
python3 ../../unfreeze_pdfindex.py higgsCombine_initial.MultiDimFit.mH125.root initial_float.root

# 20 jobs of 1000 toys, seed s = 400000 + j: background-only toys, then the fixed and
# envelope fits on the same toys (the driver runs the jobs in parallel with xargs -P)
D=$PWD
for j in $(seq 1 20); do s=$((400000 + j)); mkdir -p jobs/j$j && cd jobs/j$j
combine -m 125 -d $D/higgsCombine_initial.MultiDimFit.mH125.root -M GenerateOnly --setParameters MH=125 \
    --freezeParameters MH --expectSignal 0 -n _toy_ --saveToys --snapshotName MultiDimFit -t 1000 -s $s \
  && mv higgsCombine_toy_*.root toys.root
combine -m 125 -d $D/higgsCombine_initial.MultiDimFit.mH125.root -M Significance --snapshotName MultiDimFit \
    --cminDefaultMinimizerStrategy 0 --setParameters MH=125,$P=$i --expectSignal 0 --freezeParameters MH,$P \
    -n _fixed_ -t 1000 $XRTD --toysFile toys.root --X-rtd ADDNLL_RECURSIVE=1 -s $s \
  && mv higgsCombine_fixed_*.root fit_fixed.root
combine -m 125 -d $D/initial_float.root -M Significance --snapshotName MultiDimFit --cminDefaultMinimizerStrategy 0 \
    --setParameters MH=125 --expectSignal 0 --freezeParameters MH -n _envelope_ -t 1000 \
    $XRTD --toysFile toys.root --X-rtd ADDNLL_RECURSIVE=1 -s $s \
  && mv higgsCombine_envelope_*.root fit_envelope.root
cd $D; done

# merge and plot (in $OUT/${c}_$f)
hadd -f fit_fixed.root jobs/j*/fit_fixed.root; hadd -f fit_envelope.root jobs/j*/fit_envelope.root
python3 ../../SummaryBiasSignificance.py --use-mplhep          # -> plots/summary_significance.png
python3 ../../plot_sigbias_truths.py $OUT                       # overview of all configurations
```

`SummaryBiasSignificance.py` compares the rate of toys with Z above each threshold for
the envelope fit, the fixed fit and a Gaussian. For M900, cat0 and cat1 have bern1 only,
so the envelope and fixed fits are the same model. They agree, and P(Z > 2) ≈ 0.021
against the Gaussian 0.023.

### 6b. Full combination

`run_resonant_bias_suite.sh` (part C) runs three significance tests on the full card.
Each uses the step 6 job (generate, then the fixed and envelope Significance fits on the
same toys); what changes is the initial fit and which pdfindices the fixed fit freezes.

| Test | Initial fit | Fixed fit freezes | Toys, seeds |
|---|---|---|---|
| base (`${TAG}_sigbias`) | the step 1 fit to data, every envelope floating | every category at its best fit | 40 jobs × 50 = 2000, seeds 123456–123495 |
| truths (`${TAG}_sigbias_truths/<cat>_<func>`) | full card, r = 0, that category frozen to `func` and the others at best fit (plus `base`, all at best fit) | every category at those indices | 20 × 1000 per truth, seeds 200001–200020 |
| percat (`${TAG}_sigbias_percat/<cat>_<func>`) | that category's own card, frozen to `func` (as step 6) | that category | 20 × 1000 per truth, seeds 300001–300020 |

For truths, the initial fit is:

```bash
ALLIDX=pdfindex_hgg_cat0Resolved_13TeV=0,...,pdfindex_hgg_cat4Resolved_13TeV=2   # best fits, truth category replaced
combine -m 125 -d $SRC/Datacard.root -M MultiDimFit --cminDefaultMinimizerStrategy 0 \
    --setParameters MH=125,r=0,$P=$i --freezeParameters MH,r,$P -P lumi_13TeV_corr_151617 \
    -n _initial --saveWorkspace --saveSpecifiedIndex $(echo $ALLIDX | sed 's/=[0-9]*//g') $XRTD
python3 ../unfreeze_pdfindex.py higgsCombine_initial.MultiDimFit.mH125.root initial_float.root
```

The fixed fit then uses `--setParameters MH=125,$ALLIDX --freezeParameters MH,<all pdfindex names>`.
Each configuration is merged and plotted as in step 6, and `plot_sigbias_truths.py` on
`${TAG}_sigbias_truths` and `${TAG}_sigbias_percat` makes the overview plots.

### 6c. Observed significance on data (cross-check)

The same Significance fit as the toy jobs, on the data, for the full card and for each
category's own card, envelope and fixed. `--uncapped 1` keeps the sign of a deficit.
It uses the step 1 workspace and the per-category workspaces from 6b:

```bash
XRTD="$XRTD --X-rtd ADDNLL_RECURSIVE=1"
OPT="-M Significance -m 125 --cminDefaultMinimizerStrategy 0 --uncapped 1 --rMin -10 --rMax 10 $XRTD"
ALLIDX=pdfindex_hgg_cat0Resolved_13TeV=0,pdfindex_hgg_cat1Resolved_13TeV=0,pdfindex_hgg_cat2Resolved_13TeV=0,pdfindex_hgg_cat3Resolved_13TeV=0,pdfindex_hgg_cat4Resolved_13TeV=2
mkdir -p M900_v4_obs_significance && cd M900_v4_obs_significance
# full card: envelope, then every category frozen at its best fit
combine $OPT -d ../M900_v4_dropfunc/Datacard.root --setParameters MH=125 --freezeParameters MH -n _comb_envelope
combine $OPT -d ../M900_v4_dropfunc/Datacard.root --setParameters MH=125,$ALLIDX \
    --freezeParameters MH,$(echo $ALLIDX | sed 's/=[0-9]*//g') -n _comb_fixed
# one category on its own card (repeat for each c, with its best-fit index i)
c=cat4Resolved; i=2; P=pdfindex_hgg_${c}_13TeV
combine $OPT -d ../M900_v4_sigbias_percat/ws/$c.root --setParameters MH=125 --freezeParameters MH -n _${c}_envelope
combine $OPT -d ../M900_v4_sigbias_percat/ws/$c.root --setParameters MH=125,$P=$i --freezeParameters MH,$P -n _${c}_fixed
cd ..
```

Each log ends with `Significance: <Z>`. Envelope and fixed agree to 10⁻³ or better
for M900 resolved. This step looks at the unblinded data; skip it while the analysis
is blinded.

## 7. Drivers that run whole studies

They run everything above, detached, and publish plots to `public_html`:

| Script | What it runs |
|---|---|
| `run_resonant_bias_suite.sh <TAG> <card> <X> "<title>"` | the full-card study (steps 4b, 5 tables and 6b): every category, all four pull tests at r_inj = 0 and X, r_inj = 0 with the floor, and the three significance tests |
| `run_resonant_bias_suite_small.sh` | reduced version for slow cards (M500): r_inj = 0 with the floor only, no significance tests, at most `MAXCORES` (default 40) combine processes |
| `run_resonant_bias_suite_rexp.sh` | companion to `_small`: r_inj = X only, all four tests |
| `run_M900_v4_cat4only_suite.sh` | cat4 card prep; first cat4 test (window ±2.3672); cat0/cat1 significance (step 6) |
| `run_M900_v4_cat4only_variants.sh` | cat4 V1 then V2 with window ±421.875, tables, r_fit plots |
| `run_M900_v4_cat01_suite.sh` | cat0 and cat1 alone (envelope test, own windows, with/without floor); full card minus cat0 and minus cat1 (cat4 test, ±2.3672) to find what drives the full-card failures |
| `run_M900_v4_cat3only_suite.sh` | cat3 alone, as cat4 (computes its own r_exp and floor) |
| `run_M900_v4_noCat0_ownwin.sh` | full card minus cat0 with its own window ±13.4375 (cat4 test, with/without floor) |

Run order: the full-card drivers need the step 1 inputs first. The cat4 and cat3
suites prepare their own card; `run_M900_v4_cat4only_variants.sh` needs
`run_M900_v4_cat4only_suite.sh` first, and `run_M900_v4_noCat0_ownwin.sh` needs
`run_M900_v4_cat01_suite.sh` first. The cat0/cat1 suite, the no-cat0 script and the
failure tables compare against `M900_v4_fullenv`, so run the full-card study first.

```bash
./prep_resonant_inputs.sh M900_v4 $CARDDIR/Datacard_2016-2025_allcats.txt
setsid nohup ./run_resonant_bias_suite.sh M900_v4 $CARDDIR/Datacard_2016-2025_allcats.txt 2.3672 "M900 resolved" \
    > M900_v4_suite.log 2>&1 < /dev/null &
setsid nohup ./run_M900_v4_cat4only_variants.sh > M900_v4_cat4only_variants.log 2>&1 < /dev/null &
```

The cat4 drivers also call `make_cat4only_slides.py`, which is not in the repository;
without it they print an error at that step and carry on.

Before running them under another account, edit these paths, which are hardcoded near
the top of each driver: the `setup_ff.sh` and CMSSW paths, `CARDDIR`, the `WEB` output
directory, and the path to `make_plot_webpage.py`. That last script is not part of
this repository.

## 8. Reference results (M900 v4 resolved)

1000 toys per combination; ranges are over the four truth functions of the envelope
test. "In plot" is the number of toys in the pull histogram.

| Run | r_inj | Window | Failed | At rMin | In plot | median_pull_fixed |
|---|---|---|---|---|---|---|
| full card, cat4 envelope test | 0 | ±2.3672 | 61–75 | 275–305 | 600–646 | −0.23 to −0.08 |
| full card, cat4 envelope test | 2.3672 | [0, 4.7344] | 0 | 34–38 | 879–898 | −0.04 to +0.03 |
| full card, cat4 envelope test, floor | 0 | [−0.4958, 2.3672] | 0–5 | 416–446 | 527–575 | −0.13 to −0.05 (bern1: −5) |
| cat4 alone, envelope | 0 | ±421.875 | 0 | 4–7 | 970–982 | −0.11 to +0.02 |
| cat3 alone, envelope | 0 | ±88 | 1–3 | 3–12 | 965–981 | −0.11 to +0.08 |
| cat0 alone, envelope | 0 | ±2.4688 | 138 | 304 | 534 | −0.63 |
| cat0 alone, envelope, floor | 0 | [−0.4958, 2.4688] | 5 | 425 | 561 | −0.02 |
| cat1 alone, envelope | 0 | ±15.4375 | 9 | 314 | 667 | −0.05 |

Wrongfit, cat4 alone, r_inj = 0: bern1 truth fitted with exp1, pow1 or lau1 gives medians
of +0.21 to +0.33; exp1, pow1 or lau1 truth fitted with bern1 gives −0.17 to −0.34
(`M900_v4_cat4only_win422_median_tables.md`).

Significance, cat0 and cat1 each on their own card (step 6, 20 000 toys): P(Z > 2) =
0.021 for the envelope and fixed fits in both categories (Gaussian 0.0228).

The full tables are `StandardStudies/M900_v4_cat01_failures.md` and
`M900_v4_cat3only_failures.md` (written by the drivers), and the median tables
`*_median_tables.md`.
