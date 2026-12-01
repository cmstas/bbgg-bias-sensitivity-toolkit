#!/usr/bin/env python3
"""Check that the combine in the environment normalises RooDoubleCBFast correctly, for n ~ 1 (broken in v10.5.1)
and for large n (broken by e5a59771 alone), and optionally for every DCB in a workspace.
Analytic integral over the mass range vs forced numeric integration; FAIL above 0.1%.
usage: vk_check_dcb.py [ws.root]"""
import sys, ROOT
ROOT.gROOT.SetBatch(True); ROOT.gErrorIgnoreLevel = ROOT.kFatal; ROOT.RooMsgService.instance().setGlobalKillBelow(ROOT.RooFit.FATAL)
ROOT.gSystem.Load("libHiggsAnalysisCombinedLimit")
def ratio(pdf, x):
    s = ROOT.RooArgSet(x); a = pdf.createIntegral(s).getVal()
    c = ROOT.RooNumIntConfig(ROOT.RooAbsReal.defaultIntegratorConfig()); c.setEpsAbs(1e-10); c.setEpsRel(1e-8)
    n = pdf.createIntegral(s, ROOT.RooFit.NumIntConfig(c)); pdf.forceNumInt(True); n = pdf.createIntegral(s).getVal(); pdf.forceNumInt(False)
    return a / n
bad = 0
x = ROOT.RooRealVar("x", "x", 125, 100, 180); keep = []
# shapes taken from the bbgg cards: n2 ~ 1 (M400 single-H, broken in v10.5.1), n2 = 266 (broken by e5a59771 alone), typical
for mu, sg, a1, n1, a2, n2 in ((124.6, 3.162, 1.14, 4.331, 2.686, 1.001), (124.754, 1.749, 1.000, 24.832, 1.907, 266.483), (124.7, 2.376, 1.0, 10.59, 2.105, 20.0)):
    v = [ROOT.RooRealVar(f"{k}_{n1}_{n2}", k, val) for k, val in (("m", mu), ("s", sg), ("a1", a1), ("n1", n1), ("a2", a2), ("n2", n2))]
    keep += v
    p = ROOT.RooDoubleCBFast(f"dcb_{n1}_{n2}", "", x, *v); keep.append(p)
    r = ratio(p, x); ok = abs(r - 1) < 1e-3; bad += not ok
    print(f"  n1 {n1:8g} n2 {n2:8g}: analytic / numeric = {r:.5f}  {'OK' if ok else 'FAIL'}")
if len(sys.argv) > 1:
    F = ROOT.TFile.Open(sys.argv[1]); w = F.Get("w"); nd = 0
    for p in w.allPdfs():
        if p.ClassName() != "RooDoubleCBFast": continue
        xs = [o for o in p.getObservables(w.allVars())] or [w.var("CMS_hgg_mass")]
        r = ratio(p, xs[0]); nd += 1
        if abs(r - 1) > 1e-3: bad += 1; print(f"  FAIL {p.GetName()}: {r:.4f}")
    print(f"  {nd} DCBs in {sys.argv[1]} checked")
print("DCB CHECK", "FAILED: use a combine with the RooDoubleCBFast fix" if bad else "PASSED"); sys.exit(1 if bad else 0)
