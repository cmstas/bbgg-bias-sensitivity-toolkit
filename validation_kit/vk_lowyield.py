#!/usr/bin/env python3
"""B2G low-yield check: low-count categories with the background x1 and x10 (signal unchanged), true-function fits.
Per category and injection: failed fits (status < 0), fit_status != 0 (B2G), median pull and Gaussian mean/width of the
pull ((r - r_inj)/sigma, sigma on the side facing r_inj), bias in units of the toy spread.
usage: vk_lowyield.py <multimass dir> [...]   (reads mu/ and mu_x10/ under each)"""
import ROOT, glob, json, math, sys
import numpy as np
ROOT.gROOT.SetBatch(True); ROOT.gErrorIgnoreLevel = ROOT.kFatal
def gfit(v):
    h = ROOT.TH1F("h", "", 40, -4, 4); h.SetDirectory(ROOT.nullptr)   # owned by Python only (deleting it by hand double-frees under ROOT 6.36)
    for x in v: h.Fill(x)
    f = ROOT.TF1("f", "gaus", -4, 4); h.Fit(f, "QN0L")
    out = (f.GetParameter(1), abs(f.GetParameter(2))); return out
out = {}
print(f"{'mass':5s} {'category':12s} {'bkg':3s} {'r_inj':>6s} {'toys':>5s} {'failed':>7s} {'status!=0':>9s} | {'median pull':>11s} {'Gauss mean':>10s} {'width':>6s} | {'bias(spread)':>12s}")
for d in sys.argv[1:]:
    info = json.load(open(f"{d}/info.json")); RC = info["rexp_comb"]; rinj = {"r0": 0.0, "r1": RC, "r2": 3 * RC}
    mass = "M" + "".join(c for c in d.split("/")[-1].split("_")[0] if c.isdigit())
    for sub, lab in (("mu", "x1"), ("mu_x10", "x10")):
        for cat in sorted(c for c, ci in info["cats"].items() if ci["lowstat"]):
            for rd in ("r0", "r1", "r2"):
                fs = glob.glob(f"{d}/{sub}/{cat}/samefit/t0_bern1/{rd}/j*/fitDiagnostics_fit.root")
                if not fs: continue
                rs, pulls, nt, nf, nn0 = [], [], 0, 0, 0
                for fn in fs:
                    F = ROOT.TFile.Open(fn); t = F.Get("tree_fit_sb") if F else None
                    if not t: continue
                    for e in t:
                        nt += 1
                        if e.fit_status != 0: nn0 += 1
                        if e.fit_status < 0 or not math.isfinite(e.r): nf += 1; continue
                        rs.append(e.r); s = e.rLoErr if e.r > rinj[rd] else e.rHiErr
                        if s > 0: pulls.append((e.r - rinj[rd]) / s)
                    F.Close()
                if len(rs) < 50: continue
                q16, q50, q84 = np.quantile(rs, [.16, .5, .84]); gm, gw = gfit(pulls)
                rec = dict(n=nt, failed=nf / nt, status_not0=nn0 / nt, median_pull=float(np.median(pulls)), gauss_mean=gm, gauss_width=gw,
                           bias_spread=float((q50 - rinj[rd]) / (0.5 * (q84 - q16))))
                out[f"{mass} {cat} {lab} {rd}"] = rec
                print(f"{mass:5s} {cat:12s} {lab:3s} {rinj[rd]:6.3g} {nt:5d} {100*rec['failed']:6.1f}% {100*rec['status_not0']:8.1f}% | {rec['median_pull']:+11.3f} {gm:+10.3f} {gw:6.2f} | {rec['bias_spread']:+12.3f}")
json.dump(out, open("lowyield.json", "w"), indent=1)
