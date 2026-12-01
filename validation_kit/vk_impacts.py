#!/usr/bin/env python3
"""Blinded nuisance-parameter pulls, constraints and impacts on the Asimov dataset (no data_obs is ever fitted).

Input: a full-card workspace and the background normalisations from sideband data (vk_setup.py writes both).
  1. Impacts (combineTool.py -M Impacts) on the Asimov dataset generated with the pre-fit nuisances and r = r_inj
     (default: the median expected limit). Each category's pdfindex is frozen at its fTest best-fit function; the
     background-shape parameters and normalisations are left floating but are not ranked (they are summarised in 3).
  2. Pulls and constraints from the same fits: on Asimov the pull is 0 by construction, so the information is the
     post-fit / pre-fit width (constraint). Constraints below 0.8 are flagged.
  3. Uncertainty breakdown on r: total; background-model parameters frozen; all constrained nuisances frozen (statistical,
     including the background-model parameters, the usual H->gg convention).
Blinding guard: every combine call is checked to contain "-t -1" and never "--toysFrequentist".
usage: vk_impacts.py <massdir with ws.root, setp.txt, asym.txt> [--rinj X] [--rmin X] [--tag T] [--parallel N] [--excl regex,...]
  typical: --rinj 0 --rmin <r_phys> --tag r0 ; --rinj 1 --tag r1 ; default r_inj = r_exp"""
import argparse, json, os, re, subprocess, sys
p = argparse.ArgumentParser()
p.add_argument("dir"); p.add_argument("--rinj", type=float, default=None); p.add_argument("--parallel", type=int, default=8)
p.add_argument("--excl", default="rgx{env_pdf_.*},rgx{shapeBkg_.*__norm},rgx{pdfindex_.*}")
p.add_argument("--combinetool", default=os.environ.get("VK_COMBINETOOL", "combineTool.py"))
p.add_argument("--rmin", type=float, default=0.0, help="lower r bound; for r_inj = 0 use the physical bound from vk_rphys.py")
p.add_argument("--tag", default=None, help="output subdirectory impacts_<tag> (default: impacts)")
p.add_argument("--reuse", action="store_true", help="skip the impact fits if impacts.json exists")
p.add_argument("--plotimpacts", default=os.environ.get("VK_PLOTIMPACTS", "plotImpacts.py"))
a = p.parse_args()
D = os.path.abspath(a.dir); O = f"{D}/impacts" + (f"_{a.tag}" if a.tag else ""); os.makedirs(O, exist_ok=True)

def sh(cmd, cwd=O, check=True):
    if "combine" in cmd and ("-t -1" not in cmd or "toysFrequentist" in cmd):
        sys.exit(f"[BLINDING GUARD] refusing to run a fit that is not on the pre-fit Asimov dataset:\n{cmd}")
    r = subprocess.run(cmd, shell=True, cwd=cwd, capture_output=True, text=True)
    if check and r.returncode: sys.exit(f"[ERROR] {cmd}\n{r.stdout[-2000:]}{r.stderr[-2000:]}")
    return r.stdout

import ROOT
ROOT.gROOT.SetBatch(True); ROOT.gErrorIgnoreLevel = ROOT.kWarning
ROOT.gSystem.Load("libHiggsAnalysisCombinedLimit")
F = ROOT.TFile.Open(f"{D}/ws.root"); w = F.Get("w")
idx = {}
it = w.allCats()
for c in it:
    if c.GetName().startswith("pdfindex_"): idx[c.GetName()] = c.getIndex()
F.Close()
setp = open(f"{D}/setp.txt").read().strip()
r50 = float(re.search(r"Expected 50.0%: r < ([0-9.eE+-]+)", open(f"{D}/asym.txt").read()).group(1))
R = a.rinj if a.rinj is not None else r50
SET = setp + "," + ",".join(f"{k}={v}" for k, v in idx.items())
FRZ = "MH," + ",".join(idx)
XR = ("--cminDefaultMinimizerStrategy 0 --X-rtd MINIMIZER_freezeDisassociatedParams --X-rtd MINIMIZER_multiMin_hideConstants "
      "--X-rtd MINIMIZER_multiMin_maskConstraints")
BASE = f"-d {D}/ws.root -m 125 -t -1 --expectSignal {R:g} --setParameters {SET} --freezeParameters {FRZ} --rMin {a.rmin:g} --rMax {6*max(R, r50):g} --robustFit 1 {XR}"
CT = f"{a.combinetool} -M Impacts {BASE} --exclude '{a.excl}'"
if not (a.reuse and os.path.exists(f"{O}/impacts.json")):
    sh(f"{CT} --doInitialFit")
    sh(f"{CT} --doFits --parallel {a.parallel}")
    sh(f"{CT} -o impacts.json")
sh(f"{a.plotimpacts} -i impacts.json -o impacts --per-page 30 --label-size 0.035", check=False)
# 2. pulls and constraints
imp = json.load(open(f"{O}/impacts.json"))
rows = []
for q in imp["params"]:
    pre, fit = q["prefit"], q["fit"]
    wpre = pre[2] - pre[0]; wfit = fit[2] - fit[0]
    pull = (fit[1] - pre[1]) / (0.5 * wpre) if wpre > 0 else None
    rows.append(dict(name=q["name"], pull=pull, constraint=wfit / wpre if wpre > 0 else None, impact_hi=q["r"][2] - q["r"][1],
                     impact_lo=q["r"][0] - q["r"][1], type=q.get("type", "")))
rows.sort(key=lambda x: -max(abs(x["impact_hi"]), abs(x["impact_lo"])))
# 3. breakdown on r (singles: 68% interval with different parameter groups frozen)
def width(extra_frz):
    o = sh(f"combine -M MultiDimFit --algo singles {BASE.replace('--freezeParameters ' + FRZ, '--freezeParameters ' + FRZ + extra_frz)} -n _bd", cwd=O)
    m = re.search(r"r\s*:\s*([+-]?[0-9.eE+-]+)\s+([+-][0-9.eE+-]+)/([+-][0-9.eE+-]+)", o)
    return (float(m.group(2)), float(m.group(3))) if m else (None, None)
tot = width("")
nobkg = width(",var{env_pdf_.*},var{shapeBkg_.*__norm}")   # NB: rgx{} is silently ignored by --freezeParameters; var{} works
stat = width(",allConstrainedNuisances")   # statistical incl. background-model parameters (Hgg convention)
syst_only_bkg = None
out = dict(r_inj=R, r50=r50, pdfindex=idx, n_params=len(rows), params=rows, breakdown=dict(total=tot, bkg_model_frozen=nobkg, stat_incl_bkg_model=stat))
json.dump(out, open(f"{O}/summary.json", "w"), indent=1)
print(f"{os.path.basename(D)}: r_inj {R:g}, {len(rows)} ranked nuisances; sigma_r total {tot}, bkg-model params frozen {nobkg}, stat (constrained nuisances frozen, bkg model floating) {stat}")
print("  constrained below 0.8:", [(x['name'], round(x['constraint'], 2)) for x in rows if x['constraint'] is not None and x['constraint'] < 0.8] or "none")
print("  top 10 impacts (+1/-1 sigma on r, relative to r_inj):")
for x in rows[:10]: print(f"    {x['name']:45s} {x['impact_hi']/R:+.3f} {x['impact_lo']/R:+.3f}  constraint {x['constraint']:.2f}")
