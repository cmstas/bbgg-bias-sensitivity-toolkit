#!/usr/bin/env python3
"""Collect the combined-card mu-bias toys (MultiDimFit singles: quantileExpected -1 = best fit, -0.32/+0.32 = 68% CL edges).
Per configuration and injection, separately for the envelope fit (env) and the true-function fit (same):
  pull = (r_hat - r_inj) / sigma, sigma = error on the side facing r_inj (as in the per-category test)
  failed = toy generated but no best fit returned by that fit (counted per fit, never as the union of the two fits)
  bad    = best fit returned, but no usable interval or r_hat within 2% of the window edge
  medians: median_good (only usable pulls), median_fixed (bad toys at -/+5, the submitBiasTests convention),
           median_all (bad and failed toys at -/+5, the B2G convention). A failed toy goes to the side where the other
           fit put r_hat on the same toy; if both fits failed it goes to -5 and is counted in n_failed_side_unknown
           (at r_inj = 0 failures come from fits driven to signal + background < 0, i.e. r_hat below r_inj).
  paired shift = (r_hat_env - r_hat_same) / sigma_same on the same toys = bias added by the envelope.
usage: combmu_collect.py <combmu/MASS dir> <out json>
"""
import ROOT, glob, json, os, sys, collections
import numpy as np
ROOT.gErrorIgnoreLevel = ROOT.kFatal
D, OUTJ = sys.argv[1], sys.argv[2]
meta = json.load(open(f"{D}/meta.json"))
cfg = {l.split("|")[0]: l.rstrip("\n").split("|") for l in open(f"{D}/configs.txt")}

def read(fn):
    toys = collections.defaultdict(dict)
    if not os.path.exists(fn) or os.path.getsize(fn) == 0: return toys
    f = ROOT.TFile.Open(fn); t = f.Get("limit") if f else None
    if not t: return toys
    for e in t:
        toys[int(e.iToy)][round(float(e.quantileExpected), 2)] = float(e.r)
    f.Close()
    return toys

def pulls(toys, rinj, lo, hi):
    out = {}
    for i, q in toys.items():
        if -1.0 not in q: continue
        r = q[-1.0]; a, b = q.get(-0.32), q.get(0.32)
        edge = abs(r - lo) < 0.02 * (hi - lo) or abs(hi - r) < 0.02 * (hi - lo)
        if a is None or b is None or b <= a or edge:
            out[i] = (r, None, None); continue
        s_lo, s_hi = r - a, b - r
        s = s_lo if r > rinj else s_hi
        out[i] = (r, (r - rinj) / s if s > 0 else None, 0.5 * (s_lo + s_hi))
    return out

def summary(d, other, allkeys, rinj):
    """d, other: {(job, toy): (r_hat, pull or None, sigma)} for this fit and the other fit on the same toys."""
    good = np.array([p for r, p, s in d.values() if p is not None])
    bad = [5.0 if r > rinj else -5.0 for r, p, s in d.values() if p is None]
    failed = [k for k in allkeys if k not in d]
    side, unknown = [], 0
    for k in failed:
        if k in other: side.append(5.0 if other[k][0] > rinj else -5.0)
        else: side.append(-5.0); unknown += 1
    fixed = np.concatenate([good, bad]); every = np.concatenate([good, bad, side])
    med = lambda a: float(np.median(a)) if len(a) else None
    err = lambda a: float(1.2533 * a.std() / np.sqrt(len(a))) if len(a) else None
    return dict(n_expected=len(allkeys), n_result=len(d), n_failed=len(failed), failed_frac=len(failed) / max(len(allkeys), 1),
                n_failed_side_unknown=unknown, n_bad=len(bad), n=len(d),
                median_good=med(good), median_fixed=med(fixed), median_all=med(every),
                err_median=err(fixed), err_median_all=err(every))

res = []
for m in meta["configs"]:
    ID = m["id"]; _, RINJ, LO, HI, *_ = cfg[ID]
    rinj, lo, hi = float(RINJ), float(LO), float(HI)
    files = sorted(glob.glob(f"{D}/res_{ID}_*_env.root"))
    if not files: continue
    env, same, allkeys = {}, {}, []
    for fe in files:
        j = fe.split("_")[-2]
        allkeys += [(j, i) for i in range(1, meta["nt"] + 1)]
        for i, v in pulls(read(fe), rinj, lo, hi).items(): env[(j, i)] = v
        for i, v in pulls(read(fe.replace("_env.root", "_same.root")), rinj, lo, hi).items(): same[(j, i)] = v
    if not env and not same: continue
    keys = [k for k in env if k in same and env[k][1] is not None and same[k][1] is not None]
    d = np.array([(env[k][0] - same[k][0]) / same[k][2] for k in keys])
    union = len(set(env) | set(same))
    res.append(dict(id=ID, label=m["label"], r_inj=rinj, truths=m["truths"], n_expected=len(allkeys),
                    n_toys_either_fit=union, env=summary(env, same, allkeys, rinj), same=summary(same, env, allkeys, rinj),
                    paired=dict(n=len(d), mean=float(d.mean()) if len(d) else None, err_mean=float(d.std() / np.sqrt(len(d))) if len(d) else None,
                                median=float(np.median(d)) if len(d) else None, rms=float(d.std()) if len(d) else None)))
json.dump(dict(rexp_comb=meta["rexp_comb"], default=meta["default"], results=res), open(OUTJ, "w"), indent=1)
f = lambda x, w=7: f"{x:+{w}.3f}" if x is not None else " " * (w - 3) + "nan"
print(f"{'config':28s} {'r_inj':>6s} {'exp':>4s} | {'env failed':>10s} {'bad':>4s} {'med(drop)':>9s} {'med(bad+-5)':>11s} {'med(all+-5)':>11s} | "
      f"{'same failed':>11s} {'med(bad+-5)':>11s} {'med(all+-5)':>11s} | {'paired mean':>11s}")
for r in res:
    e, s, p = r["env"], r["same"], r["paired"]
    print(f"{r['label']:28s} {r['r_inj']:6.3g} {r['n_expected']:4d} | {100*e['failed_frac']:9.1f}% {e['n_bad']:4d} {f(e['median_good'], 9)} {f(e['median_fixed'], 11)} {f(e['median_all'], 11)} | "
          f"{100*s['failed_frac']:10.1f}% {f(s['median_fixed'], 11)} {f(s['median_all'], 11)} | {f(p['mean'], 8)}+-{p['err_mean'] or 0:.3f}")
print("failed = no best fit from that fit; med(all+-5) puts failed toys on the side of the other fit's r_hat (-5 if both failed)")
