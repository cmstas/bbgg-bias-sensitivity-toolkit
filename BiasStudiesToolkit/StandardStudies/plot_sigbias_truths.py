#!/usr/bin/env python3
"""Overview of the significance-bias runs for several truth models
(run_M900_v4_res_sigbias_truths.sh): for each configuration, the Type-1 error
rate of the envelope fit relative to the fixed (truth) fit and to the Gaussian,
vs Z. One column per category under test (base = every category at best fit).

Usage: plot_sigbias_truths.py <outdir>   -> <outdir>/overview_sigbias_truths.{png,pdf}
       and <outdir>/overview_sigbias_truths.json (rates at Z = 1, 1.5, 2, 2.5)
"""
import glob
import json
import math
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import uproot

import argparse
ap = argparse.ArgumentParser()
ap.add_argument("outdir")
ap.add_argument("--title", default="M900_v4 resolved, background-only toys: bias in significance per truth model")
args = ap.parse_args()
out = args.outdir
Z = np.linspace(0, 3, 61)
p_gaus = np.array([(1 - math.erf(z / math.sqrt(2))) / 2 for z in Z])
Z_THR = 4  # same cut as SummaryBiasSignificance.py: Z >= 4 treated as failed


def rates(path):
    z = uproot.open(path)["limit"].arrays(["limit"], library="np")["limit"]
    z = z[z < Z_THR]
    k = np.array([np.sum(z > t) for t in Z], dtype=float)
    n = len(z)
    return k / n, np.sqrt(np.maximum(k, 1)) / n, n


cfgs = sorted(d for d in os.listdir(out) if os.path.isfile(os.path.join(out, d, "fit_envelope.root")))
# one column per category prefix ("base" = everything at best fit, first)
groups = {"base": [c for c in cfgs if c == "base"]}
for cat in sorted({c.split("_")[0] for c in cfgs if c != "base"}):
    groups[cat] = [c for c in cfgs if c.split("_")[0] == cat]
groups = {k: v for k, v in groups.items() if v}
standalone = "base" not in groups  # per-category study: each column is a category fitted alone

colors = {"bern1": "#1b6fb5", "exp1": "#e07b1a", "pow1": "#3a9e48", "lau1": "#8c4bb0", "base": "black",
          "bern2": "#5fa8e8", "bern3": "#0b3d6b", "exp2": "#f2b36b", "exp3": "#a3510a",
          "pow2": "#86cf8f", "lau2": "#c299db"}
fig, axs = plt.subplots(2, len(groups), figsize=(5 * len(groups), 8), sharex=True, sharey="row", squeeze=False)
summary = {}
for col, (grp, members) in enumerate(groups.items()):
    for cfg in members:
        d = os.path.join(out, cfg)
        pf, ef, nf = rates(os.path.join(d, "fit_fixed.root"))
        pe, ee, ne = rates(os.path.join(d, "fit_envelope.root"))
        func = "base" if cfg == "base" else cfg.split("_")[-1]
        lab = "best fit everywhere" if cfg == "base" else f"truth {func}"
        ok = pf > 0
        r_fix = np.where(ok, pe / np.where(ok, pf, 1), np.nan)
        r_gau = pe / p_gaus
        axs[0][col].plot(Z, r_fix, color=colors.get(func, "gray"), label=lab)
        axs[0][col].fill_between(Z, r_fix * (1 - ee / np.maximum(pe, 1e-12)), r_fix * (1 + ee / np.maximum(pe, 1e-12)),
                                 color=colors.get(func, "gray"), alpha=0.15)
        axs[1][col].plot(Z, r_gau, color=colors.get(func, "gray"), label=lab)
        axs[1][col].plot(Z, pf / p_gaus, color=colors.get(func, "gray"), ls=":", lw=1)
        summary[cfg] = {"n_fixed": int(nf), "n_envelope": int(ne)}
        for t in (1.0, 1.5, 2.0, 2.5):
            i = int(np.argmin(abs(Z - t)))
            summary[cfg][f"Z>{t}"] = {"envelope": pe[i], "fixed": pf[i], "gaussian": p_gaus[i],
                                     "env_over_fixed": (pe[i] / pf[i]) if pf[i] else None}
    axs[0][col].set_title("all categories at best fit" if grp == "base"
                          else (f"{grp} alone" if standalone else f"{grp} under test"), fontsize=13)
    for row in (0, 1):
        ax = axs[row][col]
        ax.axhspan(0.9, 1.1, color="limegreen", alpha=0.15)
        ax.axhspan(1.1, 1.2, color="orange", alpha=0.15)
        ax.axhspan(0.8, 0.9, color="orange", alpha=0.15)
        ax.axhline(1, color="k", ls="--", lw=1)
        ax.set_ylim(0.5, 1.5)
        ax.set_xlim(0, 3)
        ax.legend(fontsize=10, loc="upper left", frameon=False)
    axs[1][col].set_xlabel("Z-score", fontsize=13)
axs[0][0].set_ylabel("Type-1 rate: envelope / fixed", fontsize=13)
axs[1][0].set_ylabel("Type-1 rate / Gaussian\n(solid envelope, dotted fixed)", fontsize=13)
fig.suptitle(args.title, fontsize=14)
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(out, f"overview_sigbias_truths.{ext}"))
with open(os.path.join(out, "overview_sigbias_truths.json"), "w") as f:
    json.dump(summary, f, indent=1)
print(f"[INFO] wrote {out}/overview_sigbias_truths.(png|pdf|json)")
