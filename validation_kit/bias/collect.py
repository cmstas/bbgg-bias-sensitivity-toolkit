#!/usr/bin/env python3
"""Collect significance- and mu-bias toy outputs into one json per mass.
  collect.py multimass <MM/TAG dir> <out.json> [<dir with r_inj = 0 outputs, for categories whose r0 ran elsewhere>]
  collect.py m900first <out.json>      (the first M900 runs: sigalt/, sigcat2/, toolkit rev_* dirs)
Pull definition and fixed-pull median follow plot_bias_pull_FitDiagnostics.py (submitBiasTests.py rules):
error on the side facing r_inj (mean of the two if lopsided >3x); failed fits -5; edge toys without error -/+5;
|pull|>=5 clipped to +-5. 'median_good' drops failed/edge toys (pull-plot median).
"""
import ROOT, glob, json, os, sys, math
import numpy as np
ROOT.gROOT.SetBatch(True)
P = 5.0

def read_sig(pat):
    out = {}
    for f in glob.glob(pat):
        tf = ROOT.TFile.Open(f)
        t = tf.Get("limit") if tf else None
        if not t: continue
        for e in t:
            if e.iToy > 0 and math.isfinite(e.limit):
                out[(os.path.dirname(f), e.iToy)] = e.limit
    return out

def sig_record(a_pat, t_pat):
    A = read_sig(a_pat); B = read_sig(t_pat) or A
    keys = [k for k in A if k in B]
    a = np.array([A[k] for k in keys]); b = np.array([B[k] for k in keys])
    if not len(a): return None
    rec = {"n": int(len(a)), "median_Z_ana": float(np.median(a)), "median_Z_truth": float(np.median(b)),
           "mean_dZ": float(np.mean(a - b)), "median_dZ": float(np.median(a - b))}
    for z in (1, 2, 2.5, 3):
        rec[f"P_ana_{z}"] = float(np.mean(a > z)); rec[f"P_truth_{z}"] = float(np.mean(b > z))
    rec["zgrid"] = [round(x, 2) for x in np.arange(0, 4.01, 0.1)]
    rec["P_ana_grid"] = [float(np.mean(a > z)) for z in rec["zgrid"]]
    rec["P_truth_grid"] = [float(np.mean(b > z)) for z in rec["zgrid"]]
    return rec

def mu_record(files, rin, rmin, rmax):
    tol = 1e-3 * (rmax - rmin); good, allp = [], []
    n = dict(n_toys=0, n_failed=0, n_at_rmin=0, n_at_rmax=0)
    for f in files:
        tf = ROOT.TFile.Open(f); t = tf.Get("tree_fit_sb") if tf else None
        if not t: continue
        for e in t:
            n["n_toys"] += 1
            r, lo, hi, sym = e.r, e.rLoErr, e.rHiErr, e.rErr
            if e.fit_status < 0:
                n["n_failed"] += 1; allp.append(-P); continue
            at_min, at_max = r <= rmin + tol, r >= rmax - tol
            n["n_at_rmin"] += at_min; n["n_at_rmax"] += (at_max and not at_min)
            lops = lo > 0 and hi > 0 and (lo / hi > 3 or hi / lo > 3)
            err = sym if (lo <= 0 or hi <= 0 or lops) else (lo if r > rin else hi)
            if err > 0:
                p = (r - rin) / err
                if abs(p) < P:
                    allp.append(p)
                    if not (at_min or at_max) and lo > 0.05 and hi > 0.05: good.append(p)
                else: allp.append(math.copysign(P, p))
            elif at_min or at_max: allp.append(-P if at_min else P)
    if not allp: return None
    sd = np.std(good, ddof=1) if len(good) > 1 else float("nan")
    return dict(n, n_good=len(good), median_fixed=float(np.median(allp)),
                err_median=float(math.sqrt(math.pi / 2) * sd / math.sqrt(len(allp))),
                median_good=float(np.median(good)) if good else float("nan"),
                hist=np.histogram(np.clip(good, -4.99, 4.99), bins=40, range=(-5, 5))[0].tolist())

def multimass(d, outp, d0=None):
    info = json.load(open(f"{d}/info.json")); rc = info["rexp_comb"]; rinj = [0.0, rc, 3 * rc]
    res = {"tag": info["tag"], "rexp_comb": rc, "cats": info["cats"], "sig": [], "mu": []}
    for cat, ci in info["cats"].items():
        for t in ci["truths"]:
            k, tn = t["index"], t["name"]
            for ri, r in enumerate(rinj):
                base = f"{d}/sig/{cat}/t{k}_{tn}/r{ri}"
                if ri == 0 and d0 and not glob.glob(base): base = f"{d0}/sig/{cat}/t{k}_{tn}/r0"
                rec = sig_record(f"{base}/j*/higgsCombine_fitAna.*.root", f"{base}/j*/higgsCombine_fitTruth.*.root")
                if rec: res["sig"].append(dict(rec, cat=cat, truth=tn, in_env=t["in_envelope"], r_inj=r, r_label=["0", "1x", "3x"][ri]))
                if ci["lowstat"]: continue
                W = ci["mu_window_halfwidth"]
                for mode in ("envelope", "samefit"):
                    fs = glob.glob(f"{d}/mu/{cat}/{mode}/t{k}_{tn}/r{ri}/j*/fitDiagnostics_fit.root")
                    if not fs and ri == 0 and d0: fs = glob.glob(f"{d0}/mu/{cat}/{mode}/t{k}_{tn}/r0/j*/fitDiagnostics_fit.root")
                    rec = mu_record(fs, r, r - W, r + W)
                    if rec: res["mu"].append(dict(rec, cat=cat, truth=tn, in_env=t["in_envelope"], mode=mode, r_inj=r, r_label=["0", "1x", "3x"][ri]))
    json.dump(res, open(outp, "w"))

def m900first(outp):
    R = os.path.dirname(os.path.abspath(__file__)); res = {"tag": "M900_v4 (first runs)", "rexp_comb": 2.3672, "sig": [], "mu": []}
    lab = {"0": "0", "2.3672": "1x", "7.1016": "3x"}
    for cat, names, afit, base in (("cat0Resolved", ["bern1", "exp1", "pow1", "bern2"], "fitBern1", f"{R}/sigalt"),
                                   ("cat1Resolved", ["bern1", "exp1", "pow1", "bern2"], "fitBern1", f"{R}/sigalt"),
                                   ("cat2Resolved", ["bern1", "exp1", "pow1", "lau1", "bern2"], "fitEnv", f"{R}/sigcat2")):
        nenv = 1 if afit == "fitBern1" else 4
        for dd in glob.glob(f"{base}/{cat}/t*_r*"):
            k = int(os.path.basename(dd)[1]); r = dd.split("_r")[-1]
            if r not in lab: continue
            rec = sig_record(f"{dd}/j*/higgsCombine_{afit}.*.root", f"{dd}/j*/higgsCombine_fitTruth.*.root")
            if rec: res["sig"].append(dict(rec, cat=cat, truth=names[k], in_env=k < nenv, r_inj=float(r), r_label=lab[r]))
    S = f"{R}/toolkit/StandardStudies"
    for cat, dd, W, rl in (("cat2Resolved", "rev_cat2_win2x", 89.5, {"0": "0", "2.3672": "1x", "44.75": "own"}),
                           ("cat4Resolved", "rev_cat4_win900", 900, {"0": "0", "2.3672": "1x"})):
        for mode in ("envelope", "samefit"):
            for f in glob.glob(f"{S}/{dd}/fitDiagnostics.fit_{cat}_full_{mode}_truth_*_rInjPm*.root"):
                b = os.path.basename(f); tn = b.split("_truth_")[1].split("_fit_")[0]; r = b.split("_r")[-2].split("_")[0] if False else b.split("_fit_")[1].split("_r", 1)[1].split("_rInjPm")[0]
                if r not in rl: continue
                rec = mu_record([f], float(r), float(r) - W, float(r) + W)
                if rec: res["mu"].append(dict(rec, cat=cat, truth=tn, in_env=True, mode=mode, r_inj=float(r), r_label=rl[r]))
    json.dump(res, open(outp, "w"))

if sys.argv[1] == "multimass": multimass(sys.argv[2], sys.argv[3], sys.argv[4] if len(sys.argv) > 4 else None)
else: m900first(sys.argv[2])
