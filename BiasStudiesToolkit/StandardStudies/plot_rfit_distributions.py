#!/usr/bin/env python3
"""Plot the fitted signal strength r itself (not the pull) from the toy fits of
run_full_envelope_bias.sh / run_dropfunc_envelope_bias.sh.

For every fitDiagnostics.fit_<NAME>.root in each run directory it draws the r_fit
distribution of the toys, with r_inj, the POI fit window and the median marked,
and the fractions of failed fits and of fits stuck at either edge of the window.
It also makes one overview grid per (category, test, r_inj).

Outputs, per run directory:
    <run_dir>/rfit_plots/<test>/r<value>/rfit_<NAME>.png      one per combination
    <run_dir>/rfit_plots/overview_<cat>_<test>_r<value>.png   grid of all truths/fits
    <run_dir>/rfit_plots/rfit_summary.json                    numbers on the plots

The window is parsed from the name (_rInjPm<X>: [r_inj - X, r_inj + X]). For
_rMinPos runs pass the floor with --floor (rMin = max(r_inj - X, floor), never
above r_inj, as in run_full_envelope_bias.sh).

Usage: plot_rfit_distributions.py <run_dir> [<run_dir> ...] [--floor F] [--title-prefix TXT]
"""
import argparse
import glob
import json
import math
import os
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import uproot

NAME_RE = re.compile(
    r"^fitDiagnostics\.fit_(?P<cat>cat\w+?)_(?:full_(?P<mode>envelope|wrongfit|samefit)|(?P<drop>dropfunc))"
    r"(?P<leg>_[a-z]+)?_truth_(?P<truth>[a-z]+\d*)(?:_fit_(?P<fit>[a-z]+\d*))?"
    r"_r(?P<r>-?[0-9.]+?)(?:_rInjPm(?P<pm>[0-9.]+))?(?P<pos>_rMinPos)?\.root$")


def window(r_inj, pm, floor):
    lo, hi = (r_inj - pm, r_inj + pm) if pm is not None else (-5.0, 5.0)
    if floor is not None and lo < floor:
        lo = min(floor, r_inj)
    return lo, hi


def load(path):
    with uproot.open(path) as f:
        if "tree_fit_sb" not in f:
            return None
        t = f["tree_fit_sb"]
        return {k: t[k].array(library="np") for k in ("r", "rLoErr", "rHiErr", "fit_status")}


def stats(d, lo, hi):
    n = len(d["r"])
    ok = d["fit_status"] >= 0
    r = d["r"][ok]
    eps = 1e-3 * (hi - lo)
    at_lo = np.abs(r - lo) < eps
    at_hi = np.abs(r - hi) < eps
    return {
        "n_toys": int(n), "n_ok": int(ok.sum()),
        "frac_failed": float(1 - ok.mean()) if n else math.nan,
        "frac_at_rmin": float(at_lo.mean()) if len(r) else math.nan,
        "frac_at_rmax": float(at_hi.mean()) if len(r) else math.nan,
        "median_r": float(np.median(r)) if len(r) else math.nan,
        "mean_r": float(np.mean(r)) if len(r) else math.nan,
        "std_r": float(np.std(r)) if len(r) else math.nan,
        "median_rErr": float(np.median(0.5 * (d["rLoErr"][ok] + d["rHiErr"][ok]))) if len(r) else math.nan,
    }, r


def draw(ax, r, info, s, compact=False):
    lo, hi = info["rmin"], info["rmax"]
    bins = np.linspace(lo, hi, 41)
    ax.hist(np.clip(r, lo, hi), bins=bins, histtype="stepfilled", color="#4C72B0", alpha=0.35, edgecolor="#4C72B0")
    ax.axvline(info["r_inj"], color="#C44E52", lw=2, label=f"r_inj = {info['r_inj']:g}")
    ax.axvline(s["median_r"], color="black", ls="--", lw=1.5, label=f"median = {s['median_r']:.3f}")
    for x in (lo, hi):
        ax.axvline(x, color="gray", ls=":", lw=1)
    ax.set_xlim(lo - 0.03 * (hi - lo), hi + 0.03 * (hi - lo))
    ax.set_xlabel("r_fit")
    ax.set_ylabel("toys / bin")
    txt = (f"N ok = {s['n_ok']}/{s['n_toys']}\n"
           f"failed = {100 * s['frac_failed']:.1f}%\n"
           f"at rMin = {100 * s['frac_at_rmin']:.1f}%\n"
           f"at rMax = {100 * s['frac_at_rmax']:.1f}%\n"
           f"window [{lo:.3g}, {hi:.3g}]")
    ax.text(0.98, 0.97, txt, transform=ax.transAxes, ha="right", va="top", fontsize=7 if compact else 9,
            bbox=dict(facecolor="white", alpha=0.8, edgecolor="none"))
    ax.legend(loc="upper left", fontsize=7 if compact else 9, frameon=False)


def label(info):
    if info["test"] == "dropfunc":
        return f"gen {info['truth']}, fit envelope − {info['truth']}"
    if info["test"] == "envelope":
        return f"gen {info['truth']}, fit envelope"
    return f"gen {info['truth']}, fit {info['fit']} (frozen)"


def main():
    p = argparse.ArgumentParser()
    p.add_argument("run_dirs", nargs="+")
    p.add_argument("--floor", type=float, default=None, help="rMin floor used for _rMinPos fits")
    p.add_argument("--title-prefix", default="")
    a = p.parse_args()

    for run in a.run_dirs:
        out = os.path.join(run, "rfit_plots")
        os.makedirs(out, exist_ok=True)
        groups, summary = {}, {}
        for path in sorted(glob.glob(os.path.join(run, "fitDiagnostics.fit_*.root"))):
            m = NAME_RE.match(os.path.basename(path))
            if not m:
                print(f"[SKIP] unparsed name {path}")
                continue
            g = m.groupdict()
            r_inj = float(g["r"])
            pm = float(g["pm"]) if g["pm"] else None
            floor = a.floor if g["pos"] else None
            if g["pos"] and floor is None:
                print(f"[WARN] {path} is _rMinPos but no --floor given; window drawn without the floor")
            lo, hi = window(r_inj, pm, floor)
            test = "dropfunc" if g["drop"] else g["mode"]
            info = dict(cat=g["cat"], test=test, truth=g["truth"], fit=g["fit"] or "envelope",
                        r_inj=r_inj, rmin=lo, rmax=hi)
            try:
                d = load(path)
            except Exception as e:  # truncated file from a failed job
                print(f"[SKIP] {path}: {e}")
                continue
            if d is None or len(d["r"]) == 0:
                print(f"[SKIP] {path}: no tree_fit_sb entries")
                continue
            s, r = stats(d, lo, hi)
            name = os.path.basename(path)[len("fitDiagnostics.fit_"):-len(".root")]
            summary[name] = {**info, **s}

            fig, ax = plt.subplots(figsize=(7, 5))
            draw(ax, r, info, s)
            ax.set_title(f"{a.title_prefix}{info['cat']} {test}: {label(info)}", fontsize=10)
            d_out = os.path.join(out, test, f"r{g['r']}")
            os.makedirs(d_out, exist_ok=True)
            fig.tight_layout()
            fig.savefig(os.path.join(d_out, f"rfit_{name}.png"), dpi=110)
            plt.close(fig)
            groups.setdefault((info["cat"], test, g["r"]), []).append((info, s, r))

        for (cat, test, rv), items in sorted(groups.items()):
            items.sort(key=lambda x: (x[0]["truth"], x[0]["fit"]))
            n = len(items)
            ncol = min(4, n)
            nrow = math.ceil(n / ncol)
            fig, axes = plt.subplots(nrow, ncol, figsize=(4.2 * ncol, 3.3 * nrow), squeeze=False)
            for ax, (info, s, r) in zip(axes.flat, items):
                draw(ax, r, info, s, compact=True)
                ax.set_title(label(info), fontsize=9)
            for ax in list(axes.flat)[n:]:
                ax.axis("off")
            fig.suptitle(f"{a.title_prefix}{cat} {test}, r_inj = {rv}: r_fit distributions", fontsize=12)
            fig.tight_layout()
            fig.savefig(os.path.join(out, f"overview_{cat}_{test}_r{rv}.png"), dpi=100)
            plt.close(fig)

        with open(os.path.join(out, "rfit_summary.json"), "w") as f:
            json.dump(summary, f, indent=1)
        print(f"[INFO] {run}: {len(summary)} combinations, {len(groups)} overviews -> {out}")


if __name__ == "__main__":
    main()
