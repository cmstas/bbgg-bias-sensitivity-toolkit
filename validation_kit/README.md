# validation_kit: blinded validation of the X→HH→bbγγ resonant statistical model

Reruns, on any set of cards, everything done in the bias-test review (Nov–Dec 2026):
F-test reproduction and goodness of fit, nuisance pulls / constraints / impacts, saturated GoF,
bias tests (per category, combined card, leave-one-out, bias of the method itself), toys vs asymptotic.
Everything is blinded: no fit, count or plot uses data in 120–130 GeV until the `unblind` stage, which refuses to run
unless `VK_UNBLIND=yes`.

## Quick start (uaf-4)
```
cd ~/bbgg_bias_review/validation_kit      # or a copy of this directory
vi config.sh                              # VK_FF (flashggFinalFit area), MASSES, VK_WORK, VK_CMSSW, VK_FTEST_CMSSW
./vk_run.sh check                         # combine must normalise RooDoubleCBFast correctly (see below)
./vk_run.sh tarball                       # once: CMSSW tarball for condor
./vk_run.sh setup                         # all masses; or ./vk_run.sh setup M900
./vk_run.sh check                         # again: now also every DCB of the full cards
./vk_run.sh ftest                         # F-test + sideband saturated GoF, results/sideband_gof_<M>.txt
./vk_run.sh impacts                       # results/impacts_<M>.txt/.json (Asimov at r = r_exp)
./vk_run.sh satgof ; ./vk_run.sh rphys
./vk_run.sh bias1     # condor; wait     → ./vk_run.sh collect1
./vk_run.sh bias2     # condor; wait     → ./vk_run.sh collect2
./vk_run.sh limcov    # local: coverage of the 95% CL limit at r_exp and 2 r_exp → results/limit_coverage_<M>.txt
./vk_run.sh lowyield  # condor, after bias1; wait → ./vk_run.sh collect_lowyield  (background x10 → results/lowyield.txt)
./vk_run.sh report
```
Options: `VK_DRYRUN=1` prints the condor submissions instead of sending them; `VK_LIMCOV_JOBS` x `VK_LIMCOV_TOYS`
(default 20 x 25) toys per coverage point; `VK_TRUTH="pdfindex_...=k,shapeBkg_..._norm=N" VK_LIMCOV_TAG=lau1 ./vk_run.sh limcov M400`
generates the coverage toys from another envelope member. `collect2` counts failed fits per fit (envelope and true
function separately) and also gives the median with failed toys at ±5 (`med(all+-5)`); `limcov` collects with
`vk_limit_coverage_collect.py`.
Impacts at other injections: `python3 vk_impacts.py $VK_WORK/full/M400 --rinj 0 --rmin <r_phys> --tag r0`
(r_phys from `vk_rphys.py`; use it as rMin whenever r̂ can go negative, otherwise fits fail where s + b < 0).

## Requirements
* A CMSSW with combine **including the RooDoubleCBFast fix** (`VK_CMSSW`): v11.1.0 + the bounded tail integral in
  CMSSW_16_0_0 (branch `v11.1.0-dcbfix`; built at `~mmasciov/bbgg_bias_review/cmsfix11/CMSSW_16_0_0`). Releases
  without the fix mis-normalise DCBs with n ≈ 1 (v10.5.1) or overflow for large n (e5a59771, v11.1.0): `check` fails.
  The first review round used v10.5.1 + e5a59771 + the same fix (`~mmasciov/bbgg_bias_review/cmsfix/CMSSW_14_1_0_pre4`).
* combineTool.py and plotImpacts.py come with combine (since v10); set `VK_CH` only to use a CombineHarvester area instead.
* The flashggFinalFit CMSSW (`VK_FTEST_CMSSW`, CMSSW_14_1_0_pre4): stage `envelopes` rebuilds fTest there.
* For condor stages: a valid proxy (`X509_USER_PROXY`), and on uaf-4 keep ≤ ~150 jobs released at a time.

## Files
| file | what |
|---|---|
| `config.sh` | paths, mass points (full-card tags; tags tested per category) |
| `vk_run.sh` | stage driver |
| `vk_check_dcb.py` | DCB analytic vs numeric integral (reference shapes + every DCB of a workspace) |
| `vk_sideband_gof.py` | per category, sideband data only: fits of every envelope member, saturated (Baker–Cousins) χ² with toy p-values, F-test steps, default-function choice, boundary-truth flags |
| `vk_impacts.py` | blinded pulls, constraints, impacts (combineTool.py on Asimov), σ_r breakdown; blinding guard on every command |
| `vk_rphys.py` | physical lower bound on r (s + b ≥ 0) per channel and combined |
| `bias/` | the bias-test chain of the review (mm_setup.py … method_bias.py), paths moved to env vars |

## Known issues found by the review (to fix upstream of the cards)
* **fTest goodness of fit is inert**: `getGoodnessOfFit()` uses `RooExtendPdf::createChi2` on the unbinned dataset
  (a `RooXYChi2Var`), which returns χ² = 0, so p = 1 for every function (and the toy branch compares toys to that 0).
  Fix: binned saturated (or Pearson) χ² on the sidebands with the same statistic for data and toys, then rerun fTest.
  `vk_sideband_gof.py` gives the p-values the requirement intended.
* **Boundary truths**: Bernstein coefficients enter as p²; fTest fits that end at p ≈ 0 make truths that bias r even
  when fitted with themselves. They are flagged, not removed; quote the envelope-added bias separately.
* `--freezeParameters rgx{...}` is silently ignored by combine: use `var{...}`.
* text2workspace renames the background normalisation to `shapeBkg_bkg_mass_<chan>__norm`: set that name.
* GenerateOnly uses r ≤ 20 unless `--rMax` is given.
