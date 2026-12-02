#!/usr/bin/env python3
"""Collect the leave-one-out combined fits: pull of the combined r and the per-toy shift relative to the full-envelope
fit on the same toys ((r_loo - r_env)/sigma_env).
  failed = toy generated but no best fit from the leave-one-out fit (counted per fit)
  bad    = best fit returned, but no usable interval or r_hat within 2% of the window edge
  medians: median_good (usable pulls only), median_fixed (bad toys at -/+5), median_all (bad and failed toys at -/+5;
           a failed toy goes to the side of the full-envelope fit's r_hat on the same toy, -5 if that failed too).
usage: loo_collect.py <combmu/MASS dir> <out json>
"""
import json, glob, os, sys
import numpy as np
import ROOT
ROOT.gErrorIgnoreLevel = ROOT.kFatal
D, OUTJ = sys.argv[1], sys.argv[2]
cfg = {l.split("|")[0]: l.rstrip("\n").split("|") for l in open(f"{D}/configs.txt")}
lmeta = json.load(open(f"{D}/loo/meta.json"))
NT = int(os.environ.get("VK_LOO_NT", "250"))     # toys per leave-one-out job (vk_run.sh bias2 submits NT=250)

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
        files = glob.glob(f"{D}/loo/res_{m['tag']}_{ID}_*_loo.root")
        if not files: continue
        loo, env, allkeys = {}, {}, []
        for fl in files:
            j = fl.split("_")[-2]; allkeys += [(j, i) for i in range(1, NT + 1)]
            for i, q in read(fl).items(): loo[(j, i)] = pull(q, rinj, lo, hi)
            for i, q in read(f"{D}/res_{ID}_{j}_env.root").items(): env[(j, i)] = pull(q, rinj, lo, hi)
        loo = {k: v for k, v in loo.items() if v is not None}; env = {k: v for k, v in env.items() if v is not None}
        good = np.array([p for r, p, s in loo.values() if p is not None])
        bad = [5.0 if r > rinj else -5.0 for r, p, s in loo.values() if p is None]
        failed = [k for k in allkeys if k not in loo]
        side = [(5.0 if env[k][0] > rinj else -5.0) if k in env else -5.0 for k in failed]
        fixed = np.concatenate([good, bad]); every = np.concatenate([good, bad, side])
        keys = [k for k in loo if k in env and loo[k][1] is not None and env[k][1] is not None]
        d = np.array([(loo[k][0] - env[k][0]) / env[k][2] for k in keys])
        res.append(dict(tag=m["tag"], cat=m["cat"], left_out=m["left_out"], id=ID, r_inj=rinj, n=len(loo), n_expected=len(allkeys),
                        n_failed=len(failed), failed_frac=len(failed) / len(allkeys), n_failed_side_unknown=sum(k not in env for k in failed),
                        n_missing=len(failed), n_bad=len(bad),
                        median_fixed=float(np.median(fixed)) if len(fixed) else None, median_good=float(np.median(good)) if len(good) else None,
                        median_all=float(np.median(every)) if len(every) else None,
                        err_median=float(1.2533 * fixed.std() / np.sqrt(len(fixed))) if len(fixed) else None,
                        shift_vs_env=dict(n=len(d), mean=float(d.mean()) if len(d) else None, rms=float(d.std()) if len(d) else None)))
json.dump(res, open(OUTJ, "w"), indent=1)
f = lambda x, w=8: f"{x:+{w}.3f}" if x is not None else " " * (w - 3) + "nan"
print(f"{'left out (= truth)':28s} {'r_inj':>6s} {'exp':>4s} | {'failed':>7s} {'bad':>4s} {'med(drop)':>9s} {'med(bad+-5)':>11s} {'med(all+-5)':>11s} | {'shift vs full env':>17s}")
for r in res:
    s = r["shift_vs_env"]
    print(f"{r['tag']:28s} {r['r_inj']:6.3g} {r['n_expected']:4d} | {100*r['failed_frac']:6.1f}% {r['n_bad']:4d} {f(r['median_good'], 9)} {f(r['median_fixed'], 11)} {f(r['median_all'], 11)} | "
          f"{f(s['mean'])} (rms {s['rms'] or 0:.2f})")
