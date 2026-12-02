#!/usr/bin/env python3
"""Physical lower bound on r per channel: the smallest r for which s(m) + b(m) >= 0 everywhere in 100-180 GeV,
at nominal nuisances and the given background normalisations. r_phys(channel) = -min_m b(m)/s(m); for a combined
fit the bound is the largest of the channels' values. No data used.
usage: vk_rphys.py <ws.root> [setParameters string]"""
import sys, ROOT
ROOT.gROOT.SetBatch(True); ROOT.gErrorIgnoreLevel = ROOT.kFatal
ROOT.gSystem.Load("libHiggsAnalysisCombinedLimit")
F = ROOT.TFile.Open(sys.argv[1]); w = F.Get("w")
if len(sys.argv) > 2:
    for kv in sys.argv[2].split(","):
        k, v = kv.split("="); x = w.var(k) or w.cat(k)
        if x: (x.setIndex(int(float(v))) if x.InheritsFrom("RooCategory") else x.setVal(float(v)))
r = w.var("r"); m = w.var("CMS_hgg_mass") or w.var("mass")
res = {}
chans = [c.first for c in w.cat("CMS_channel")] if w.cat("CMS_channel") else sorted({p_.GetName()[len("pdf_bin"):].replace("_nuis", "").replace("_bonly", "") for p_ in w.allPdfs() if p_.GetName().startswith("pdf_bin")})
for ch in map(str, chans):
    pdf = w.pdf(f"pdf_bin{ch}")
    if not pdf: continue
    if pdf.InheritsFrom("RooProdPdf"):
        for p_ in pdf.pdfList():
            if p_.GetName().startswith(f"pdf_bin{ch}") or p_.InheritsFrom("RooAddPdf"): pdf = p_; break
    add = pdf if pdf.InheritsFrom("RooAddPdf") else None
    if add is None: continue
    comps = list(zip(add.pdfList(), add.coefList()))
    sig, bkg = [], []
    for p_, c_ in comps:
        r.setVal(0); v0 = c_.getVal(); r.setVal(1); v1 = c_.getVal()
        (sig if abs(v1 - v0) > 1e-12 else bkg).append((p_, c_))
    ns = ROOT.RooArgSet(m); worst = None
    lo, hi = m.getMin(), m.getMax(); n = 4000
    for i in range(n + 1):
        m.setVal(lo + (hi - lo) * i / n)
        r.setVal(1); s = sum(c_.getVal() * p_.getVal(ns) for p_, c_ in sig)
        b = sum(c_.getVal() * p_.getVal(ns) for p_, c_ in bkg)
        if s > 0:
            q = -b / s
            if worst is None or q > worst[0]: worst = (q, m.getVal())
    res[ch] = worst
    print(f"{str(ch):40s} r_phys {worst[0]:+.4g} (at m = {worst[1]:.2f} GeV)  signal procs {len(sig)}, other {len(bkg)}")
if res: print(f"combined fit: r_phys = {max(v[0] for v in res.values()):+.4g}")
