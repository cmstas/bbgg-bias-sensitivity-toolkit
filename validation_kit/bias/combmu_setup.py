#!/usr/bin/env python3
"""Signal-strength bias of the COMBINED result (full card at one mass), for HTCondor.

Toys are generated from the combined generation card (per-category gen cards, same channel names as the analysis card).
Truth configurations (envelope members only, sideband-fit parameters, per-truth normalisation N_sb / f_sb):
  * default: every category at the analysis' preferred function (default pdfindex of the analysis workspace);
  * one-at-a-time: one envelope category set to each of its envelope members, the others at default;
  * coherent +/-: every envelope category set to the member that gave its most positive / most negative
    envelope median pull in the per-category test.
Each toy is fitted twice: analysis (all pdfindex floating) and same-function (all pdfindex frozen to the truth).
Injections 0, r_exp(comb), 3 r_exp(comb); window r_inj +/- 2.5 r_exp(comb) (~ +/-5 sigma).
usage: combmu_setup.py <multimass dir> <per-category results json or -> <outdir> <jobs per config> <toys per job>
"""
import json, os, re, subprocess, sys, zlib, itertools
MMD, RES, OUT, NJ, NT = os.path.abspath(sys.argv[1]), sys.argv[2], os.path.abspath(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
os.makedirs(OUT, exist_ok=True)
info = json.load(open(f"{MMD}/info.json"))
RC = info["rexp_comb"]

def sh(cmd):
    r = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    if r.returncode: sys.exit(f"[ERROR] {cmd}\n{r.stdout[-1500:]}{r.stderr[-1500:]}")
    return r.stdout

# channel names of the analysis card, mapped to categories
card = open(f"{MMD}/ws/allcats.txt").read()
binline = next(l for l in card.splitlines() if l.startswith("bin ") or l.startswith("bin\t"))
chans = binline.split()[1:]
chan_of = {}
for c in info["cats"]:
    m = [ch for ch in chans if ch == c or ch.endswith("_" + c)]
    if len(m) != 1: sys.exit(f"[ERROR] channel for {c}: {m}")
    chan_of[c] = m[0]

# combined generation card with identical channel names
sh(f"cd {MMD}/ws && combineCards.py " + " ".join(f"{chan_of[c]}=gen_{c}.txt" for c in info["cats"]) + f" > {OUT}/gen_comb.txt")
sh(f"text2workspace.py {OUT}/gen_comb.txt -m 125 -o {OUT}/gen_comb.root")
sh(f"cp {MMD}/ws/allcats.root {OUT}/fit_comb.root")

# default (preferred) function per category, from the analysis workspace
ROOT = __import__("ROOT"); ROOT.gROOT.SetBatch(1)
w = ROOT.TFile(f"{OUT}/fit_comb.root").Get("w")
# per-truth background normalisation: text2workspace renames each category's <pdf>_norm to
# shapeBkg_<process>_<channel>__norm in the combined workspace; CMS_hgg_<cat>_13TeV_bkgshape_norm does not exist there,
# and --setParameters on it is a no-op (the toys would keep the card's nominal normalisation)
ROOT.gSystem.Load("libHiggsAnalysisCombinedLimit")
fg = ROOT.TFile(f"{OUT}/gen_comb.root"); wg = fg.Get("w")
normvar = {}
for c in info["cats"]:
    n = [v.GetName() for v in wg.allVars() if v.GetName().endswith(f"_{chan_of[c]}__norm")]
    if len(n) != 1: sys.exit(f"[ERROR] background normalisation of {c} in gen_comb.root: {n}")
    normvar[c] = n[0]
default = {c: w.cat(f"pdfindex_hgg_{c}_13TeV").getIndex() for c in info["cats"]}

env = {c: [t for t in ci["truths"] if t["in_envelope"]] for c, ci in info["cats"].items()}
envcats = [c for c, ci in info["cats"].items() if not ci["lowstat"] and len(env[c]) > 1]

def name(c, k): return next(t["name"] for t in env[c] if t["index"] == k)

configs = {}
base = dict(default)
configs[tuple(sorted(base.items()))] = "default"
for c in envcats:
    for t in env[c]:
        a = dict(default); a[c] = t["index"]
        key = tuple(sorted(a.items()))
        configs.setdefault(key, f"{c}={t['name']}")
if RES != "-" and envcats:
    res = json.load(open(RES))
    for sign, lab in ((1, "coherent+"), (-1, "coherent-")):
        a = dict(default)
        for c in envcats:
            per = {}
            for m in res["mu"]:
                if m["cat"] == c and m["mode"] == "envelope" and m.get("in_env", True):
                    per.setdefault(m["truth"], []).append(m["median_fixed"])
            best = max(per, key=lambda tn: sign * sum(per[tn]) / len(per[tn]))
            a[c] = next(t["index"] for t in env[c] if t["name"] == best)
        configs.setdefault(tuple(sorted(a.items())), lab)

lines, clist, meta = [], [], []
for cid, (key, lab) in enumerate(configs.items()):
    a = dict(key)
    sets, frz, pidx = [], [], []
    for c, k in a.items():
        t = next(x for x in env[c] if x["index"] == k)
        sets += [f"pdfindex_hgg_{c}_13TeV={k}", f"{normvar[c]}={t['norm']}"]
        pidx.append(f"pdfindex_hgg_{c}_13TeV={k}"); frz.append(f"pdfindex_hgg_{c}_13TeV")
    for ri, r in enumerate((0.0, RC, 3 * RC)):
        ID = f"c{cid}r{ri}"
        lo, hi = r - 2.5 * RC, r + 2.5 * RC
        lines.append("|".join([ID, f"{r:g}", f"{lo:g}", f"{hi:g}", ",".join(sets), ",".join(frz), ",".join(pidx)]))
        meta.append(dict(id=ID, label=lab, r_inj=r, truths={c: name(c, k) for c, k in a.items()}))
        for j in range(NJ):
            clist.append(f"{ID} {j} {600000 + zlib.crc32(f'{OUT}_{ID}_{j}'.encode()) % 300000}")
open(f"{OUT}/configs.txt", "w").write("\n".join(lines) + "\n")
open(f"{OUT}/condor_list.txt", "w").write("\n".join(clist) + "\n")
json.dump(dict(rexp_comb=RC, default={c: name(c, k) for c, k in default.items()}, configs=meta, nt=NT, nj=NJ),
          open(f"{OUT}/meta.json", "w"), indent=1)
print(os.path.basename(OUT), "default", {c: name(c, k) for c, k in default.items()}, "configs", len(configs), "jobs", len(clist))
