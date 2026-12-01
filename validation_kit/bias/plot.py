#!/usr/bin/env python3
"""Plots from a collect.py json.  plot.py <results.json> <outdir> [<gen ws dir> for sideband-shape plots]"""
import json, os, sys, glob
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SURF, INK, INK2, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#e6e5e0"
CAT = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
RCOL = {"0": CAT[0], "1x": CAT[1], "3x": CAT[2], "own": CAT[3]}
RMARK = {"0": "o", "1x": "s", "3x": "^", "own": "D"}
plt.rcParams.update({"figure.facecolor": SURF, "axes.facecolor": SURF, "savefig.facecolor": SURF,
                     "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                     "text.color": INK, "font.size": 11, "axes.spines.top": False, "axes.spines.right": False})
res = json.load(open(sys.argv[1])); out = sys.argv[2]; os.makedirs(out, exist_ok=True)
tag = res["tag"].split(" ")[0]; rc = res["rexp_comb"]
res["sig"] = [r for r in res["sig"] if r["in_env"]]; res["mu"] = [r for r in res["mu"] if r["in_env"]]   # envelope truths only
RLAB = {"0": "r_inj = 0", "1x": f"r_inj = r_exp = {rc:.3g}", "3x": f"r_inj = 3 r_exp = {3*rc:.3g}", "own": "r_inj = r_exp(cat)"}
short = lambda c: c.replace("Resolved", " resolved").replace("Boosted", " boosted")

def rows_for(recs, cat):
    seen = []
    for r in recs:
        if r["cat"] == cat and r["truth"] not in seen: seen.append(r["truth"])
    return seen

def panel_grid(n):
    fig, axs = plt.subplots(1, n, figsize=(3.6 * n + 0.6, 3.9), squeeze=False, sharex=True)
    return fig, axs[0]

def band(ax, w=0.2):
    ax.axvspan(-w, w, color="#eeedea", zorder=0, lw=0)
    ax.axvline(0, color=INK2, lw=0.8, zorder=1)
    for x in (-w, w): ax.axvline(x, color="#b8b7b0", lw=0.8, ls="--", zorder=1)
    ax.grid(axis="x", color=GRID, lw=0.6); ax.set_axisbelow(True)

# ---- significance
from math import erf, sqrt
sig = res["sig"]
lowstat = {c: v["lowstat"] for c, v in res.get("cats", {}).items()}
for c in {r["cat"] for r in sig}:
    if c not in lowstat:
        lowstat[c] = sum(1 for t in {(r["truth"], r["in_env"]) for r in sig if r["cat"] == c} if t[1]) == 1
gauss = lambda z: 0.5 * (1 - erf(z / sqrt(2)))

def sig_dz(recs, fname, foot):
    cats = sorted({r["cat"] for r in recs})
    if not cats: return
    fig, axs = panel_grid(len(cats))
    for ax, cat in zip(axs, cats):
        truths = rows_for(recs, cat); band(ax)
        for r in recs:
            if r["cat"] != cat: continue
            y = truths.index(r["truth"]) + {"0": -0.22, "1x": 0, "3x": 0.22, "own": 0.3}[r["r_label"]]
            ax.plot(r["mean_dZ"], y, RMARK[r["r_label"]], color=RCOL[r["r_label"]], ms=8, mec=SURF, mew=1.5, zorder=3)
        ax.set_yticks(range(len(truths)))
        ax.set_yticklabels([t + ("" if any(r["truth"] == t and r["cat"] == cat and r["in_env"] for r in recs) else " *") for t in truths])
        ax.set_ylim(-0.6, len(truths) - 0.4); ax.invert_yaxis()
        ax.set_title(short(cat), loc="left", fontsize=12, color=INK)
        ax.set_xlabel("mean of Z(analysis) − Z(true function)")
    lim = max(0.3, 1.15 * max(abs(r["mean_dZ"]) for r in recs)); axs[0].set_xlim(-lim, lim)
    h = [plt.Line2D([], [], ls="", marker=RMARK[k], color=RCOL[k], ms=8, label=RLAB[k]) for k in ("0", "1x", "3x") if any(r["r_label"] == k for r in recs)]
    fig.legend(handles=h, loc="upper center", ncol=len(h), frameon=False, bbox_to_anchor=(0.5, 1.02))
    fig.text(0.01, 0.01, foot, color=INK2, fontsize=9)
    fig.tight_layout(rect=(0, 0.04, 1, 0.92)); fig.savefig(f"{out}/{fname}", dpi=150); plt.close(fig)

def sig_tail(recs, fname, ref, foot):
    """ref = 'truth': ratio analysis / true-function fit; 'gauss': ratio to the Gaussian tail, band = toy stat. error"""
    recs = [r for r in recs if r["r_label"] == "0"]; cats = sorted({r["cat"] for r in recs})
    if not cats: return
    n = len(cats)
    fig, axs = plt.subplots(2, n, figsize=(3.6 * n + 0.6, 5.6), squeeze=False, gridspec_kw={"height_ratios": [3, 1.5]}, sharex=True)
    for j, cat in enumerate(cats):
        ax, rx = axs[0][j], axs[1][j]
        rr = [r for r in recs if r["cat"] == cat]
        zg = np.array(rr[0]["zgrid"]); g = np.array([gauss(z) for z in zg])
        ax.plot(zg, g, color=INK2, lw=1, ls=":", label="Gaussian")
        rx.axhspan(0.8, 1.2, color="#eeedea", lw=0, zorder=0)
        for yv in (0.8, 1.2): rx.axhline(yv, color="#b8b7b0", lw=0.8, ls="--", zorder=1)
        rx.axhline(1, color=INK2, lw=0.8)
        for i, r in enumerate(rr):
            c = CAT[i % len(CAT)]; pa = np.array(r["P_ana_grid"]); pt = np.array(r["P_truth_grid"])
            ax.plot(zg, np.maximum(pa, 1e-5), color=c, lw=2, label=r["truth"] + ("" if r["in_env"] else " *"))
            if ref == "truth":
                ax.plot(zg, np.maximum(pt, 1e-5), color=c, lw=1.2, ls="--")
                ok = pt * r["n"] >= 10
                rx.plot(zg[ok], pa[ok] / pt[ok], color=c, lw=1.8)
            else:
                ok = g * r["n"] >= 10
                err = np.sqrt((1 - g) / (r["n"] * g))
                rx.plot(zg[ok], 1 - err[ok], color=INK2, lw=0.8, ls=":"); rx.plot(zg[ok], 1 + err[ok], color=INK2, lw=0.8, ls=":")
                rx.plot(zg[ok], pa[ok] / g[ok], color=c, lw=1.8)
        ax.set_yscale("log"); ax.set_ylim(1e-4, 0.6); ax.set_xlim(0, 3.5)
        ax.grid(color=GRID, lw=0.6); ax.set_title(short(cat), loc="left", fontsize=12); ax.legend(fontsize=8, frameon=False)
        rx.set_ylim(0.3, 1.7); rx.grid(color=GRID, lw=0.6); rx.set_xlabel("z")
    axs[0][0].set_ylabel("P(Z > z), r_inj = 0")
    axs[1][0].set_ylabel("analysis / true fn" if ref == "truth" else "toys / Gaussian")
    fig.text(0.01, 0.01, foot, color=INK2, fontsize=9)
    fig.tight_layout(rect=(0, 0.04, 1, 1)); fig.savefig(f"{out}/{fname}", dpi=150); plt.close(fig)

env = [r for r in sig if not lowstat[r["cat"]]]
low_main = [r for r in sig if lowstat[r["cat"]] and r["in_env"]]
low_alt = [r for r in sig if lowstat[r["cat"]]]
sig_dz(env, f"{tag}_sig_dZ_envelope.png", "* truth not in the envelope.  Grey band: |ΔZ| < 0.2")
sig_tail(env, f"{tag}_sig_tail_envelope.png", "truth", "solid: envelope fit; dashed: true function on the same toys; ratio where ≥10 toys pass. Grey band: ±20%")
sig_tail(low_main, f"{tag}_sig_tail_lowstat.png", "gauss", "bern1 toys fitted with bern1. Grey band: ±20%; dotted: toy statistical uncertainty on the Gaussian expectation")

# ---- mu bias: median pull per truth (two versions: bad toys at ±5, and dropped)
for MKEY, MLAB, MSUF in (("median_fixed", "median pull (bad toys at ±5)", ""), ("median_good", "median pull (bad toys dropped)", "_dropped")):
    mu = res["mu"]; mcats = sorted({r["cat"] for r in mu})
    if mcats:
        fig, axs = panel_grid(len(mcats))
        for ax, cat in zip(axs, mcats):
            truths = rows_for(mu, cat); band(ax)
            for r in mu:
                if r["cat"] != cat: continue
                y = truths.index(r["truth"]) + {"0": -0.22, "1x": 0, "3x": 0.22, "own": 0.3}[r["r_label"]]
                filled = r["mode"] == "envelope"
                ax.errorbar(r[MKEY], y, xerr=r["err_median"], fmt=RMARK[r["r_label"]], color=RCOL[r["r_label"]],
                            mfc=RCOL[r["r_label"]] if filled else SURF, ms=7, mew=1.5, elinewidth=1, capsize=0, zorder=3)
            ax.set_yticks(range(len(truths)))
            ax.set_yticklabels([t + ("" if any(r["truth"] == t and r["cat"] == cat and r["in_env"] for r in mu) else " *") for t in truths])
            ax.set_ylim(-0.6, len(truths) - 0.4); ax.invert_yaxis()
            ax.set_title(short(cat), loc="left", fontsize=12); ax.set_xlabel(MLAB)
        lim = max(0.35, 1.15 * max(abs(r[MKEY]) for r in mu)); axs[0].set_xlim(-lim, lim)
        h = [plt.Line2D([], [], ls="", marker=RMARK[k], color=RCOL[k], ms=7, label=RLAB[k]) for k in ("0", "1x", "3x", "own") if any(r["r_label"] == k for r in mu)]
        h += [plt.Line2D([], [], ls="", marker="o", color=INK2, ms=7, label="envelope fit"),
              plt.Line2D([], [], ls="", marker="o", color=INK2, mfc=SURF, ms=7, label="true-function fit")]
        fig.legend(handles=h, loc="upper center", ncol=min(len(h), 5), frameon=False, bbox_to_anchor=(0.5, 1.02))
        fig.text(0.01, 0.01, "* truth not in the envelope.  Grey band: |median pull| < 0.2", color=INK2, fontsize=9)
        fig.tight_layout(rect=(0, 0.04, 1, 0.9)); fig.savefig(f"{out}/{tag}_mu_median{MSUF}.png", dpi=150); plt.close(fig)

# ---- sideband shapes (data outside 120-130 only)
if len(sys.argv) > 3:
    import ROOT
    ROOT.gROOT.SetBatch(True); ROOT.gSystem.Load("libHiggsAnalysisCombinedLimit")
    for f in sorted(glob.glob(f"{sys.argv[3]}/gen_multipdf_*.root")):
        cat = f.split("gen_multipdf_")[1][:-5]
        w = ROOT.TFile.Open(f).Get("multipdf"); m = w.var("mass"); d = w.data(f"roodataset_data_mass_{cat}")
        mp = w.pdf(f"CMS_hgg_{cat}_13TeV_bkgshape")
        x = np.array([d.get(i).getRealValue("mass") for i in range(d.numEntries())]); x = x[(x < 120) | (x > 130)]
        bw = 4 if len(x) < 200 else 2
        edges = np.arange(100, 180 + bw, bw); cnt, _ = np.histogram(x, edges); ctr = 0.5 * (edges[1:] + edges[:-1])
        keep = (ctr < 120) | (ctr > 130)
        fig, ax = plt.subplots(figsize=(6.4, 4.2))
        ax.axvspan(120, 130, color="#eeedea", lw=0); ax.text(125, 0.97, "blinded", ha="center", va="top", transform=ax.get_xaxis_transform(), color=INK2, fontsize=9)
        grid = np.linspace(100, 180, 321); ns = ROOT.RooArgSet(m)
        m.setRange("sbx1", 100, 120); m.setRange("sbx2", 130, 180)
        nenv = res.get("cats", {}).get(cat, {}).get("n_envelope", mp.getNumPdfs())
        for i in range(nenv):
            p = mp.getPdf(i)
            fsb = sum(p.createIntegral(ns, ROOT.RooFit.NormSet(ns), ROOT.RooFit.Range(rg)).getVal() for rg in ("sbx1", "sbx2"))
            vals = []
            for g in grid:
                m.setVal(g); vals.append(p.getVal(ns))
            vals = np.array(vals) * len(x) / fsb * bw
            ax.plot(grid, vals, color=CAT[i % len(CAT)], lw=2, label=p.GetName().split("_")[-1])
        ax.errorbar(ctr[keep], cnt[keep], yerr=np.sqrt(np.maximum(cnt[keep], 1)) * (cnt[keep] > 0), fmt="o", color=INK, ms=4, label="data (sidebands)")
        ax.set_xlabel("m_γγ [GeV]"); ax.set_ylabel(f"events / {bw} GeV"); ax.set_xlim(100, 180); ax.set_ylim(bottom=0)
        ax.set_title(f"{tag} {short(cat)}: envelope members, sideband fits", loc="left", fontsize=11)
        ax.legend(fontsize=8, frameon=False, ncol=2); ax.grid(color=GRID, lw=0.6)
        fig.tight_layout(); fig.savefig(f"{out}/{tag}_{cat}_shapes.png", dpi=150); plt.close(fig)
