#!/usr/bin/env python3
"""Collect the leave-one-out combined fits: pull of the combined r (bad toys counted; median with bad toys at +/-5 and
dropped) and the per-toy shift relative to the full-envelope fit on the same toys ((r_loo - r_env)/sigma_env).
usage: loo_collect.py <combmu/MASS dir> <out json>
"""
import json, glob, os, sys
import numpy as np
sys.argv_saved = list(sys.argv)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ROOT
ROOT.gErrorIgnoreLevel = ROOT.kFatal
D, OUTJ = sys.argv[1], sys.argv[2]
cfg = {l.split("|")[0]: l.rstrip("\n").split("|") for l in open(f"{D}/configs.txt")}
lmeta = json.load(open(f"{D}/loo/meta.json"))

def read(fn):
    toys = {}
    if not os.path.exists(fn) or os.path.getsize(fn) == 0: return toys
    f = ROOT.TFile.Open(fn); t = f.Get("limit") if f else None
    if t:
        for e in t: toys.setdefault(int(e.iToy), {})[round(float(e.quantileExpected), 2)] = float(e.r)
    f.Close(); return toys

def pull(q, rinj, lo, hi):
    if -1.0 not in q: return None
    r = q[-1.0]; a, b = q.get(-0.32), q.get(0.32)
    if a is None or b is None or b <= a or abs(r - lo) < 0.02 * (hi - lo) or abs(hi - r) < 0.02 * (hi - lo): return (r, None, None)
    s = (r - a) if r > rinj else (b - r)
    return (r, (r - rinj) / s if s > 0 else None, 0.5 * (b - a))

res = []
for m in lmeta:
    for ID in m["ids"]:
        _, RINJ, LO, HI, *_ = cfg[ID]; rinj, lo, hi = float(RINJ), float(LO), float(HI)
        loo, env = {}, {}
        for fl in glob.glob(f"{D}/loo/res_{m['tag']}_{ID}_*_loo.root"):
            j = fl.split("_")[-2]
            for i, q in read(fl).items(): loo[(j, i)] = pull(q, rinj, lo, hi)
            for i, q in read(f"{D}/res_{ID}_{j}_env.root").items(): env[(j, i)] = pull(q, rinj, lo, hi)
        loo = {k: v for k, v in loo.items() if v is not None}
        if not loo: continue
        good = np.array([p for r, p, s in loo.values() if p is not None]); bad = [r for r, p, s in loo.values() if p is None]
        fixed = np.concatenate([good, [5.0 if r > rinj else -5.0 for r in bad]])
        keys = [k for k in loo if k in env and env[k] and loo[k][1] is not None and env[k][1] is not None]
        d = np.array([(loo[k][0] - env[k][0]) / env[k][2] for k in keys])
        nexp = 250 * len(glob.glob(f"{D}/loo/res_{m['tag']}_{ID}_*_loo.root"))
        res.append(dict(tag=m["tag"], cat=m["cat"], left_out=m["left_out"], id=ID, r_inj=rinj, n=len(loo), n_expected=nexp, n_missing=nexp - len(loo), n_bad=len(bad),
                        median_fixed=float(np.median(fixed)), median_good=float(np.median(good)) if len(good) else None,
                        err_median=float(1.2533 * fixed.std() / np.sqrt(len(fixed))),
                        shift_vs_env=dict(n=len(d), mean=float(d.mean()) if len(d) else None, rms=float(d.std()) if len(d) else None)))
json.dump(res, open(OUTJ, "w"), indent=1)
print(f"{'left out (= truth)':28s} {'r_inj':>6s} {'n/exp':>8s} | {'med(+-5)':>8s} {'med(drop)':>9s} {'bad':>4s} | {'shift vs full env':>17s}")
for r in res:
    s = r["shift_vs_env"]
    print(f"{r['tag']:28s} {r['r_inj']:6.3g} {r['n']:4d}/{r['n_expected']:<3d} | {r['median_fixed']:+8.3f} {r['median_good'] if r['median_good'] is not None else float('nan'):+9.3f} {r['n_bad']:4d} | "
          f"{s['mean'] if s['mean'] is not None else float('nan'):+8.3f} (rms {s['rms'] or 0:.2f})")
