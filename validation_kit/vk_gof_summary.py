#!/usr/bin/env python3
"""Blinded observed goodness of fit from vk_sideband_gof.py outputs (sideband data only).
Per category: observed saturated chi2 of the default (stored) function vs its toy distribution.
Full card (blinded): sum over categories of the default functions' observed statistics, vs the distribution of the sum
of independent per-category toy values (categories are statistically independent). Optionally one PNG per mass.
usage: vk_gof_summary.py <out.json> <name>=<sideband_gof.json or dir of per-category json> [...] [--png prefix]"""
import json, glob, os, sys, random
args = [a for a in sys.argv[1:] if not a.startswith("--")]; png = sys.argv[sys.argv.index("--png") + 1] if "--png" in sys.argv else None
if png: args = [a for a in args if a != png]
OUT, specs = args[0], args[1:]
random.seed(7); res = {}
for sp in specs:
    name, path = sp.split("=", 1)
    d = {}
    for f in (sorted(glob.glob(f"{path}/*.json")) if os.path.isdir(path) else [path]): d.update(json.load(open(f)))
    cats, obs_sum, toys = [], 0.0, []
    for ch, c in sorted(d.items()):
        mem = c["members"][c["stored_index"]]
        tv = mem.get("toy_chi2") or []
        p = sum(v >= mem["chi2"] for v in tv) / len(tv) if tv else None
        cats.append(dict(chan=ch, n_sb=c["n_sideband"], default=mem["name"].split("_")[-1], chi2=mem["chi2"], ndf=mem["ndf"], p=p, ntoys=len(tv),
                         rejected=[x["name"].split("_")[-1] for x in c["members"] if x.get("p_toys") is not None and x["p_toys"] <= 0.01]))
        obs_sum += mem["chi2"]; toys.append(tv)
    N = 20000; sums = [sum(random.choice(t) for t in toys) for _ in range(N)] if all(toys) else []
    p_sum = sum(s >= obs_sum for s in sums) / N if sums else None
    res[name] = dict(categories=cats, sum_obs=obs_sum, p_sum=p_sum, n_cat=len(cats))
    print(f"== {name}: blinded full-card (sideband) saturated GoF: sum chi2 = {obs_sum:.1f} over {len(cats)} categories, p = {p_sum}")
    for c in cats: print(f"   {c['chan']:28s} N_sb {c['n_sb']:6d} default {c['default']:6s} chi2 {c['chi2']:7.1f} ndf {c['ndf']:3d} p {c['p'] if c['p'] is not None else float('nan'):.3f}  rejected members: {c['rejected'] or '-'}")
    if png:
        import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
        n = len(cats) + 1; cols = min(n, 5); rows = (n + cols - 1) // cols
        fig, axs = plt.subplots(rows, cols, figsize=(3.3 * cols, 2.6 * rows)); axs = [a for r in (axs if rows > 1 else [axs]) for a in (r if cols > 1 else [r])]
        for ax, c, tv in zip(axs, cats, toys):
            ax.hist(tv, bins=30, color="#9AA5B1"); ax.axvline(c["chi2"], color="#C2531F", lw=2)
            ax.set_title(f"{c['chan'].split('_')[-1]} ({c['n_sb']}): {c['default']}, p = {c['p']:.2f}", fontsize=9); ax.tick_params(labelsize=8)
        ax = axs[len(cats)]; ax.hist(sums, bins=40, color="#2A78D6"); ax.axvline(obs_sum, color="#C2531F", lw=2)
        ax.set_title(f"all categories (sum): p = {p_sum:.2f}", fontsize=9, fontweight="bold"); ax.tick_params(labelsize=8)
        for a in axs[n:]: a.axis("off")
        fig.suptitle(f"{name}: saturated χ², sideband data (orange) vs toys", fontsize=11); fig.tight_layout(); fig.savefig(f"{png}_{name}.png", dpi=110); plt.close(fig)
json.dump(res, open(OUT, "w"), indent=1)
