"""Bias of the statistical method itself: toys from a function fitted with the SAME function (no background-model effect).
Per mass / category / truth / injection: r_hat bias in units of the toys' own spread (half the 16-84% range of r_hat),
coverage of the asymptotic +-1 sigma interval (should be 0.683), failed fits, and the combined card the same way.
Significance calibration of the true-function fit is read from the per-category results (P_truth vs Gaussian).
usage: method_bias.py <out json>"""
import ROOT, glob, json, math, os, re, sys
import numpy as np
from statistics import NormalDist
ROOT.gErrorIgnoreLevel = ROOT.kFatal
B = os.environ.get("VK_WORK", "/home/users/mmasciov/bbgg_bias_review"); ND = NormalDist(); out = {}
def summarize(rs, lo, hi, rinj, nfail, ntot):
    rs, lo, hi = map(np.array, (rs, lo, hi))
    if len(rs) < 50: return None
    q16, q50, q84 = np.quantile(rs, [0.16, 0.5, 0.84]); s = 0.5 * (q84 - q16)
    cov = float(np.mean((rs - lo <= rinj) & (rinj <= rs + hi)))
    return dict(n=int(len(rs)), n_fail=int(nfail), fail_frac=nfail / ntot if ntot else None, median_shift=float(q50 - rinj), toy_sigma=float(s),
                bias=float((q50 - rinj) / s) if s > 0 else None, coverage=cov)
def per_category(mass, d, rmap):
    info = json.load(open(f"{d}/info.json"))["cats"]
    for cat in sorted(os.listdir(f"{d}/mu")) if os.path.isdir(f"{d}/mu") else []:
        base = f"{d}/mu/{cat}/samefit"
        for td in sorted(os.listdir(base)) if os.path.isdir(base) else []:
            k = int(td.split("_")[0][1:])
            if k >= info[cat]["n_envelope"]: continue
            for rd in sorted(os.listdir(f"{base}/{td}")):
                if rd not in rmap: continue
                rs, lo, hi, nf, nt = [], [], [], 0, 0
                for f in glob.glob(f"{base}/{td}/{rd}/j*/fitDiagnostics_fit.root"):
                    F = ROOT.TFile.Open(f); t = F.Get("tree_fit_sb") if F else None
                    if not t: continue
                    for e in t:
                        nt += 1
                        if e.fit_status < 0 or not (math.isfinite(e.r) and e.rLoErr > 0 and e.rHiErr > 0): nf += 1; continue
                        rs.append(e.r); lo.append(e.rLoErr); hi.append(e.rHiErr)
                    F.Close()
                s = summarize(rs, lo, hi, rmap[rd], nf, nt)
                if s: out[f"{mass} {cat} {td.split('_',1)[1]} {rd}"] = dict(s, lowstat=info[cat]["lowstat"], r_inj=rmap[rd])
def combined(mass, d):
    cfg = {l.split("|")[0]: float(l.split("|")[1]) for l in open(f"{d}/configs.txt")}
    meta = {m["id"]: m for m in json.load(open(f"{d}/meta.json"))["configs"]}
    for ID, rinj in cfg.items():
        if meta[ID]["label"] != "default": continue
        rs, lo, hi, nf, nt = [], [], [], 0, 0
        for f in glob.glob(f"{d}/res_{ID}_*_same.root"):
            if os.path.getsize(f) == 0: continue
            F = ROOT.TFile.Open(f); t = F.Get("limit") if F else None; q = {}
            if t:
                for e in t: q.setdefault(int(e.iToy), {})[round(e.quantileExpected, 2)] = e.r
            F.Close(); nt += 250
            for v in q.values():
                if -1.0 in v and -0.32 in v and 0.32 in v and v[0.32] > v[-0.32]:
                    rs.append(v[-1.0]); lo.append(v[-1.0] - v[-0.32]); hi.append(v[0.32] - v[-1.0])
            nf = nt - len(rs)
        s = summarize(rs, lo, hi, rinj, nf, nt)
        if s: out[f"{mass} COMBINED default r={rinj:g}"] = dict(s, r_inj=rinj)
# VK_MB_DIRS = "M400:M400_v8;M900:M900_comb,M900_comb_lsmu;..." (multimass dirs per mass); default = the review layout
MB = [(m.split(":")[0], m.split(":")[1].split(",")) for m in os.environ["VK_MB_DIRS"].split(";")] if os.environ.get("VK_MB_DIRS") else (("M400", ["M400_v8_p"]), ("M900", ["M900_v4_p", "M900_comb_p", "M900_comb_lsmu"]), ("M2000", ["M2000_boosted_lsmu"]))
for mass, dirs in MB:
    for dn in dirs:
        d = f"{B}/multimass/{dn}"
        if not os.path.exists(f"{d}/info.json"): continue
        RC = json.load(open(f"{d}/info.json"))["rexp_comb"]
        rmap = {"r0": 0.0, "r1": RC, "r2": 3 * RC}
        if dn == "M900_v4_p": rmap = {"r0": 0.0}
        if dn == "M900_comb_p": rmap = {"r1": RC, "r2": 3 * RC}
        per_category(mass, d, rmap)
    CS = os.environ.get("VK_COMB_SUFFIX", "_p")
    if os.path.exists(f"{B}/combmu/{mass}{CS}/configs.txt"): combined(mass, f"{B}/combmu/{mass}{CS}")
# significance calibration of the true-function fit, from the per-category results
sig = {}
for mass, N in ([(m, m) for m, _ in MB] if os.environ.get("VK_MB_DIRS") else (("M400", "M400p"), ("M900", "M900p"), ("M2000", "M2000p"))):
    f = f"{B}/results/{N}.json"
    if not os.path.exists(f): continue
    for r in json.load(open(f))["sig"]:
        if not r.get("in_env", True) or r["r_label"] != "0": continue
        z2 = ND.inv_cdf(1 - r["P_truth_2"]) - 2 if 0 < r["P_truth_2"] < 1 else None
        z25 = ND.inv_cdf(1 - r["P_truth_2.5"]) - 2.5 if 0 < r["P_truth_2.5"] < 1 else None
        sig[f"{mass} {r['cat']} {r['truth']}"] = dict(dZ_2=z2, dZ_25=z25, n=r["n"])
json.dump(dict(mu=out, sig=sig), open(sys.argv[1], "w"), indent=1)
print(f"{'mass / category / truth / inj':44s} {'n':>5s} {'fail':>6s} | {'bias (toy sigma)':>16s} {'coverage':>9s}")
for k, v in out.items():
    print(f"{k:44s} {v['n']:5d} {100*(v['fail_frac'] or 0):5.1f}% | {v['bias'] if v['bias'] is not None else float('nan'):+16.3f} {v['coverage']:9.3f}")
print("\nsignificance, true-function fit, r = 0: shift dZ = Z_true - Z_asym at Z_asym = 2 and 2.5")
for k, v in sig.items():
    print(f"  {k:36s} dZ(2) {v['dZ_2'] if v['dZ_2'] is not None else float('nan'):+.2f}  dZ(2.5) {v['dZ_25'] if v['dZ_25'] is not None else float('nan'):+.2f}")
