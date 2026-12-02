#!/usr/bin/env python3
"""Coverage of the 95% CL asymptotic (CLs) upper limit, from the outputs of vk_limit_coverage.sh.
usage: vk_limit_coverage_collect.py <full/<mass> dir> [tag[=R] ...] [--json out.json]
  Without tags: every limcov/<tag> that has meta_<job>.txt files (written by vk_limit_coverage.sh: R, toys, truth).
  tag=R gives R by hand (outputs made before the meta files existed; the toy count is then unknown).
coverage = fraction of toys whose observed limit (quantileExpected = -1) is above R; nominal >= 0.95.
Toys without a limit are counted as failed and left out of the fraction."""
import ROOT, glob, json, math, os, sys
ROOT.gErrorIgnoreLevel = ROOT.kFatal
args = sys.argv[1:]; out = None
if "--json" in args:
    i = args.index("--json"); out = args[i + 1]; del args[i:i + 2]
D = args[0]
specs = args[1:] or sorted(os.path.basename(p) for p in glob.glob(f"{D}/limcov/*") if glob.glob(f"{p}/meta_*.txt"))
res = {}
print(f"{'tag':26s} {'R':>9s} {'truth':>10s} {'toys':>6s} {'failed':>7s} {'coverage':>16s}")
for s in specs:
    tag, _, Rgiven = s.partition("="); d = f"{D}/limcov/{tag}"
    metas = [open(f).read().split(None, 2) for f in glob.glob(f"{d}/meta_*.txt")]
    Rs = {float(m[0]) for m in metas}
    if Rgiven: R = float(Rgiven)
    elif len(Rs) == 1: R = Rs.pop()
    else: print(f"{tag}: R unknown or not unique ({sorted(Rs)}); give it as {tag}=R"); continue
    ngen = sum(int(m[1]) for m in metas) if metas else None
    truths = sorted({m[2].strip() for m in metas if len(m) > 2}) or ["?"]
    lims = []
    for fn in glob.glob(f"{d}/higgsCombine_lim*.AsymptoticLimits.mH125.*.root"):
        F = ROOT.TFile.Open(fn); t = F.Get("limit") if F else None
        if t:
            for e in t:
                if abs(e.quantileExpected + 1) < 1e-3 and math.isfinite(e.limit): lims.append(float(e.limit))
        if F: F.Close()
    n = len(lims)
    if not n: print(f"{tag}: no limits found"); continue
    c = sum(x > R for x in lims) / n; err = math.sqrt(c * (1 - c) / n)
    failed = (ngen - n) if ngen is not None else None
    truth = truths[0] if len(truths) == 1 else "mixed"
    res[tag] = dict(R=R, truth=truth, toys=ngen, limits=n, failed=failed, coverage=c, err=err)
    print(f"{tag:26s} {R:9.4g} {truth[:10]:>10s} {ngen if ngen is not None else '?':>6} {failed if failed is not None else '?':>7} {c:9.3f} +- {err:.3f}")
if out: json.dump(res, open(out, "w"), indent=1)
