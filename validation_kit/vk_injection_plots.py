#!/usr/bin/env python3
"""B2G-style signal-injection plots for the combined card: for the default truth configuration at each injection,
histograms of r - r_inj and of the pull (r - r_inj)/sigma (sigma on the side facing r_inj), each with a Gaussian fit
(mean, width) and the median; toys with no valid fit are counted and shown.
usage: vk_injection_plots.py <combmu dir> <out.png> <label> [config label, default 'default']"""
import glob, json, sys, math
import numpy as np
import ROOT
ROOT.gROOT.SetBatch(True); ROOT.gErrorIgnoreLevel = ROOT.kFatal
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
D, OUT, LAB = sys.argv[1:4]; CFG = sys.argv[4] if len(sys.argv) > 4 else "default"
meta = json.load(open(f"{D}/meta.json")); cfg = {l.split("|")[0]: l.split("|") for l in open(f"{D}/configs.txt")}
def read(fn):
    q = {}
    F = ROOT.TFile.Open(fn); t = F.Get("limit") if F else None
    if t:
        for e in t: q.setdefault(int(e.iToy), {})[round(float(e.quantileExpected), 2)] = float(e.r)
    if F: F.Close()
    return q
ids = [m for m in meta["configs"] if m["label"] == CFG]
fig, axs = plt.subplots(2, len(ids), figsize=(5.2 * len(ids), 7.2))
g = lambda x, a, m, s: a * np.exp(-0.5 * ((x - m) / s) ** 2)
for col, m in enumerate(sorted(ids, key=lambda m: m["r_inj"])):
    _, RINJ, LO, HI, *_ = cfg[m["id"]]; rinj, lo, hi = float(RINJ), float(LO), float(HI)
    dr, pull, nbad, ntot = [], [], 0, 0
    files = glob.glob(f"{D}/res_{m['id']}_*_env.root"); nexp = meta.get("nt", 250) * len(files)
    for fn in files:
        for q in read(fn).values():
            ntot += 1
            if -1.0 not in q: nbad += 1; continue
            r = q[-1.0]; a, b = q.get(-0.32), q.get(0.32)
            if a is None or b is None or b <= a or abs(r - lo) < 0.02 * (hi - lo) or abs(hi - r) < 0.02 * (hi - lo): nbad += 1; continue
            s = (r - a) if r > rinj else (b - r)
            if s <= 0: nbad += 1; continue
            dr.append(r - rinj); pull.append((r - rinj) / s)
    for row, (vals, xl, rng) in enumerate(((np.array(dr), "r − r_inj", None), (np.array(pull), "(r − r_inj) / σ", (-4, 4)))):
        ax = axs[row][col] if len(ids) > 1 else axs[row]
        lo_, hi_ = rng if rng else np.quantile(vals, [0.005, 0.995])
        h, e = np.histogram(vals, bins=40, range=(lo_, hi_)); c = 0.5 * (e[1:] + e[:-1])
        ax.errorbar(c, h, yerr=np.sqrt(h), fmt="o", ms=3, color="#14213D", lw=1)
        try:
            p, cov = curve_fit(g, c, h, p0=[h.max(), np.median(vals), vals.std()], sigma=np.sqrt(np.maximum(h, 1)))
            xs = np.linspace(lo_, hi_, 200); ax.plot(xs, g(xs, *p), color="#C2531F", lw=2)
            txt = f"Gauss mean {p[1]:+.3f}±{math.sqrt(cov[1][1]):.3f}\nGauss width {abs(p[2]):.3f}±{math.sqrt(cov[2][2]):.3f}"
        except Exception:
            txt = "Gaussian fit failed"
        med = np.median(vals); ax.axvline(med, color="#2A78D6", lw=1.5, ls="--")
        ax.text(0.03, 0.97, f"{txt}\nmedian {med:+.3f}\nno valid fit {nbad}, no output {nexp - ntot} (of {nexp})", transform=ax.transAxes, va="top", fontsize=9)
        ax.set_xlabel(xl); ax.set_title(f"{LAB} · r_inj = {rinj:.3g}" if row == 0 else "", fontsize=11)
        for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
fig.tight_layout(); fig.savefig(OUT, dpi=110); print("written", OUT)
