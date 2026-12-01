#!/usr/bin/env python3
"""Collect the combined-card mu-bias toys (MultiDimFit singles: quantileExpected -1 = best fit, -0.32/+0.32 = 68% CL edges).
Per configuration and injection:
  pull = (r_hat - r_inj) / sigma, sigma = error on the side facing r_inj (as in the per-category test)
  bad toy = missing interval, or r_hat within 2% of the window edge; bad toys counted, and the median
  computed with bad toys at -/+5 (submitBiasTests convention) and with them dropped;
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

res = []
for m in meta["configs"]:
    ID = m["id"]; _, RINJ, LO, HI, *_ = cfg[ID]
    rinj, lo, hi = float(RINJ), float(LO), float(HI)
    env, same, ntoy = {}, {}, 0
    for fe in sorted(glob.glob(f"{D}/res_{ID}_*_env.root")):
        j = fe.split("_")[-2]
        fs = fe.replace("_env.root", "_same.root")
        te, ts = read(fe), read(fs)
        ntoy += len(set(te) | set(ts))
        for i, v in pulls(te, rinj, lo, hi).items(): env[(j, i)] = v
        for i, v in pulls(ts, rinj, lo, hi).items(): same[(j, i)] = v
    if not env: continue
    def summary(d):
        good = np.array([p for r, p, s in d.values() if p is not None])
        bad = [r for r, p, s in d.values() if p is None]
        fixed = np.concatenate([good, [5.0 if r > rinj else -5.0 for r in bad]])
        return dict(n=len(d), n_bad=len(bad), median_fixed=float(np.median(fixed)), median_good=float(np.median(good)) if len(good) else None,
                    err_median=float(1.2533 * fixed.std() / np.sqrt(len(fixed))))
    keys = [k for k in env if k in same and env[k][1] is not None and same[k][1] is not None]
    d = np.array([(env[k][0] - same[k][0]) / same[k][2] for k in keys])
    nexp = meta["nt"] * len(glob.glob(f"{D}/res_{ID}_*_env.root"))
    res.append(dict(id=ID, label=m["label"], r_inj=rinj, truths=m["truths"], n_toys=ntoy, n_expected=nexp, n_missing=nexp - ntoy,
                    env=summary(env), same=summary(same),
                    paired=dict(n=len(d), mean=float(d.mean()) if len(d) else None, err_mean=float(d.std() / np.sqrt(len(d))) if len(d) else None,
                                median=float(np.median(d)) if len(d) else None, rms=float(d.std()) if len(d) else None)))
json.dump(dict(rexp_comb=meta["rexp_comb"], default=meta["default"], results=res), open(OUTJ, "w"), indent=1)
print(f"{'config':32s} {'r_inj':>6s} {'n/exp':>8s} | {'env med(+-5)':>12s} {'env med(drop)':>13s} {'bad':>4s} | {'same med':>8s} {'bad':>4s} | {'paired mean':>11s} {'rms':>5s}")
for r in res:
    e, s, p = r["env"], r["same"], r["paired"]
    print(f"{r['label']:32s} {r['r_inj']:6.3g} {r['n_toys']:4d}/{r['n_expected']:<3d} | {e['median_fixed']:+12.3f} {e['median_good'] if e['median_good'] is not None else float('nan'):+13.3f} {e['n_bad']:4d} | "
          f"{s['median_fixed']:+8.3f} {s['n_bad']:4d} | {p['mean'] if p['mean'] is not None else float('nan'):+8.3f}+-{p['err_mean'] or 0:.3f} {p['rms'] or 0:5.2f}")
