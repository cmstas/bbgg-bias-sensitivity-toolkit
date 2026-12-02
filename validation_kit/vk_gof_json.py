#!/usr/bin/env python3
"""Turn vk_sideband_gof.py outputs into the json that CombineHarvester's plotGof.py reads (the format of
combineTool.py -M CollectGoodnessOfFit: {mass: {channel: {"toy": [...], "obs": [x], "p": p}}}), one channel per category
(its default function) plus "all" = the sum over categories (toys: sums of independent per-category toys).
Also the B2G Gaussian fit of each toy distribution and the p-value of the observed value under that Gaussian.
usage: vk_gof_json.py <gof dir or json> <out.json> [--ntoys-sum 5000]"""
import json, glob, os, random, sys, math
import ROOT
ROOT.gROOT.SetBatch(True); ROOT.gErrorIgnoreLevel = ROOT.kFatal
src, out = sys.argv[1], sys.argv[2]; NS = int(sys.argv[sys.argv.index("--ntoys-sum") + 1]) if "--ntoys-sum" in sys.argv else 5000
d = {}
for f in (sorted(glob.glob(f"{src}/*.json")) if os.path.isdir(src) else [src]): d.update(json.load(open(f)))
def gauss_p(toys, obs):
    lo, hi = min(toys + [obs]), max(toys + [obs]); w = hi - lo
    h = ROOT.TH1F("h", "", 40, lo - 0.05 * w, hi + 0.05 * w); h.SetDirectory(ROOT.nullptr)   # owned by Python only (deleting it by hand double-frees under ROOT 6.36)
    for v in toys: h.Fill(v)
    f = ROOT.TF1("g", "gaus", lo - 0.05 * w, hi + 0.05 * w); h.Fit(f, "QN0L")
    m, s = f.GetParameter(1), abs(f.GetParameter(2))
    return m, s, 0.5 * math.erfc((obs - m) / (s * math.sqrt(2))) if s > 0 else None
js, gaus = {"125.0": {}}, {}
random.seed(11); sums_t, sum_o = [], 0.0; toys_all = []
for ch, c in sorted(d.items()):
    mem = c["members"][c["stored_index"]]; tv = mem["toy_chi2"]; o = mem["chi2"]
    key = ch.split("_")[-1]
    js["125.0"][key] = {"toy": tv, "obs": [o], "p": sum(v >= o for v in tv) / len(tv)}
    gaus[key] = dict(zip(("mean", "width", "p_gauss"), gauss_p(tv, o)), p_toys=js["125.0"][key]["p"], default=mem["name"].split("_")[-1], n_sb=c["n_sideband"])
    toys_all.append(tv); sum_o += o
sums_t = [sum(random.choice(t) for t in toys_all) for _ in range(NS)]
js["125.0"]["all"] = {"toy": sums_t, "obs": [sum_o], "p": sum(v >= sum_o for v in sums_t) / NS}
gaus["all"] = dict(zip(("mean", "width", "p_gauss"), gauss_p(sums_t, sum_o)), p_toys=js["125.0"]["all"]["p"])
json.dump(js, open(out, "w")); json.dump(gaus, open(out.replace(".json", "_gauss.json"), "w"), indent=1)
for k, g in gaus.items(): print(f"  {k:14s} p(toys) {g['p_toys']:.3f}  Gaussian mean {g['mean']:.1f} width {g['width']:.1f}  p(Gauss) {g['p_gauss']:.3f}")
