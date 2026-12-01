#!/usr/bin/env python3
"""Collect the asymptotic-validity scan.
Limits: per r point, merge HypoTestResults; CLs with the background-only Asimov as data; toy median expected limit
from a log-linear fit of CLs(r) around 0.05 (points with 0.005 < CLs < 0.4); also combine's expectedFromGrid quantiles.
Significance: Z of each background-only toy (asymptotic formula, analysis model); P(Z > z) vs the one-sided Gaussian
tail; toy-calibrated shift dZ = Phi^-1(1 - P) - z, with binomial errors.
usage: scan_collect.py <scan dir> <out.json>
"""
import glob, json, math, os, re, subprocess, sys
import numpy as np
import ROOT
ROOT.gErrorIgnoreLevel = ROOT.kFatal
ROOT.gSystem.Load("libHiggsAnalysisCombinedLimit")
SD, OUTJ = sys.argv[1], sys.argv[2]
from statistics import NormalDist
N = NormalDist()
XR = "--cminDefaultMinimizerStrategy 0 --X-rtd MINIMIZER_freezeDisassociatedParams --X-rtd MINIMIZER_multiMin_hideConstants --X-rtd MINIMIZER_multiMin_maskConstraints"
res = {}
for d in sorted(glob.glob(f"{SD}/M*"), key=lambda x: int(re.sub(r"\D", "", os.path.basename(x)))):
    name = os.path.basename(d); r = {"mass": int(re.sub(r"\D", "", name))}
    asym = {q: float(v) for q, v in re.findall(r"Expected\s+([0-9.]+)%: r < ([0-9.eE+-]+)", open(f"{d}/asym.txt").read())} if os.path.exists(f"{d}/asym.txt") else {}
    r["asym"] = asym
    # --- limits
    pts = {}
    for f in glob.glob(f"{d}/out_hn_*.root"):
        if os.path.getsize(f) < 1000: continue
        F = ROOT.TFile.Open(f); t = F.Get("toys")
        if not t: continue
        for k in t.GetListOfKeys():
            o = k.ReadObj()
            if not o.InheritsFrom("RooStats::HypoTestResult"): continue
            rv = float(k.GetName().split("_r")[1].split("_")[0])
            if rv in pts: pts[rv].Append(o)
            else: pts[rv] = o.Clone()
        F.Close()
    grid = sorted((rv, h.CLs(), h.CLsError()) for rv, h in pts.items())
    r["grid"] = grid
    sel = [(rv, c, e) for rv, c, e in grid if 0.005 < c < 0.4]
    if len(sel) >= 3:
        x = np.array([s[0] for s in sel]); y = np.log([s[1] for s in sel]); wgt = np.array([s[1] / max(s[2], 1e-6) for s in sel]) ** 2
        b, a = np.polyfit(x, y, 1, w=np.sqrt(wgt))
        r["toy_median"] = float((math.log(0.05) - a) / b) if b < 0 else None
    if pts and os.path.exists(f"{d}/ws.root"):
        subprocess.run(f"cd {d} && hadd -f grid.root out_hn_*.root > /dev/null 2>&1", shell=True)
        setp = open(f"{d}/setp.txt").read().strip(); rmax = open(f"{d}/rmax.txt").read().strip()
        q = {}
        for qq in ("0.16", "0.5", "0.84"):
            o = subprocess.run(f"cd {d} && combine -M HybridNew -d ws.root -m 125 -t -1 --expectSignal 0 --LHCmode LHC-limits --readHybridResults --grid=grid.root --expectedFromGrid {qq} --setParameters {setp} --freezeParameters MH --rMax {rmax} {XR} -n _q{qq}",
                               shell=True, capture_output=True, text=True).stdout
            m = re.search(r"Limit: r < ([0-9.eE+-]+) \+/- ([0-9.eE+-]+)", o)
            q[qq] = [float(m.group(1)), float(m.group(2))] if m else None
        r["toy_grid_quantiles"] = q
    # --- significance
    z = []
    for f in glob.glob(f"{d}/out_sig_*.root"):
        if os.path.getsize(f) < 1000: continue
        F = ROOT.TFile.Open(f); t = F.Get("limit")
        if t: z += [e.limit for e in t if e.iToy > 0 and math.isfinite(e.limit)]
        F.Close()
    z = np.array(z); r["n_sig_toys"] = int(len(z))
    sig = {}
    if len(z) > 1000:
        for zz in (1.0, 1.5, 2.0, 2.5, 3.0):
            k = int(np.sum(z > zz)); p = k / len(z); pg = 1 - N.cdf(zz)
            pe = math.sqrt(max(p * (1 - p), 1.0 / len(z)) / len(z))
            zc = N.inv_cdf(1 - p) if 0 < p < 1 else float("inf")
            zlo = N.inv_cdf(1 - min(p + pe, 0.999999)); zhi = N.inv_cdf(1 - max(p - pe, 1e-9))
            sig[str(zz)] = dict(n_above=k, p_toys=p, p_gauss=pg, ratio=p / pg, dZ=zc - zz, dZ_err=0.5 * (zhi - zlo))
    r["significance"] = sig
    res[name] = r
    a50 = asym.get("50.0"); tm = r.get("toy_median")
    print(f"{name:6s} asym median {a50 if a50 else float('nan'):.4g}  toy median {tm if tm else float('nan'):.4g}"
          f"  ({100*(tm/a50-1) if (tm and a50) else float('nan'):+.1f}%)  sig toys {len(z):6d}  "
          + "  ".join(f"z={k}: dZ {v['dZ']:+.2f}±{v['dZ_err']:.2f}" for k, v in sig.items() if k in ("2.0", "2.5", "3.0")), flush=True)
json.dump(res, open(OUTJ, "w"), indent=1)
