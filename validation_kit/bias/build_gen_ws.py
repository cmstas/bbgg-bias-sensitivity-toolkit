#!/usr/bin/env python3
"""Generation workspace: the category's envelope members (fTest sideband fits, same indices as the card)
followed by extra truths not already in the envelope -- exp1, pow1, bern2 -- fitted to the sidebands
(100-120, 130-180) only. Per-truth norm = N_sb / f_sb(pdf). Last stdout line: json summary.
usage: build_gen_ws.py <in multipdf.root> <catXResolved> <out.root>
"""
import sys, json
import ROOT
ROOT.gROOT.SetBatch(True)
ROOT.gSystem.Load("libHiggsAnalysisCombinedLimit")
ROOT.RooMsgService.instance().setGlobalKillBelow(ROOT.RooFit.ERROR)
fin, cat, fout = sys.argv[1:4]
w = ROOT.TFile.Open(fin).Get("multipdf")
mass = w.var("mass")
# only mass: any other column (e.g. NaN systematic weights) would empty every named-range selection and fit range
data = w.data(f"roodataset_data_mass_{cat}").reduce(ROOT.RooArgSet(mass))
hist = w.data(f"roohist_data_mass_{cat}")
norm = w.var(f"CMS_hgg_{cat}_13TeV_bkgshape_norm")
mp0 = w.pdf(f"CMS_hgg_{cat}_13TeV_bkgshape")
mass.setRange("sb1", 100, 120); mass.setRange("sb2", 130, 180)
nsb = data.sumEntries("(mass>=100&&mass<120)||(mass>130&&mass<=180)")
pdfs = [mp0.getPdf(i) for i in range(mp0.getNumPdfs())]
have = {p.GetName().split("_")[-1] for p in pdfs}
pfx = f"env_pdf_hgg_{cat}_13TeV"
keep = []

def fit(p, starts=None, pars=()):
    best = None
    for s in (starts or [None]):
        if s:
            for v, x in zip(pars, s): v.setVal(x)
        r = p.fitTo(data, ROOT.RooFit.Range("sb1,sb2"), ROOT.RooFit.Save(True), ROOT.RooFit.PrintLevel(-1),
                    ROOT.RooFit.Minimizer("Minuit2", "migrad"))
        if best is None or r.minNll() < best[0]:
            best = (r.minNll(), [v.getVal() for v in pars])
    for v, x in zip(pars, best[1]): v.setVal(x)

if "exp1" not in have:
    a = ROOT.RooRealVar(f"{pfx}_xexp1_p1", "", -0.03, -0.5, 0.0)
    p = ROOT.RooExponential(f"{pfx}_exp1", "", mass, a); keep += [a, p]; fit(p); pdfs.append(p)
if "pow1" not in have:
    a = ROOT.RooRealVar(f"{pfx}_xpow1_p1", "", -4.0, -30.0, 0.0)
    p = ROOT.RooGenericPdf(f"{pfx}_pow1", "", "TMath::Power(@0,@1)", ROOT.RooArgList(mass, a)); keep += [a, p]; fit(p); pdfs.append(p)
if "bern2" not in have:
    # monotonically non-increasing: Bernstein coefficients 1 >= c1 >= c2 >= 0 (c1 = p1^2, c2 = c1 q^2, p1, q in [0,1])
    p1 = ROOT.RooRealVar(f"{pfx}_xbern2_p1", "", 0.7, 0.0, 1.0)
    p2 = ROOT.RooRealVar(f"{pfx}_xbern2_q", "", 0.5, 0.0, 1.0)
    c0 = ROOT.RooConstVar(f"{pfx}_xbern2_c0", "", 1.0)
    s1 = ROOT.RooFormulaVar(f"{pfx}_xbern2_c1", "", "@0*@0", ROOT.RooArgList(p1))
    s2 = ROOT.RooFormulaVar(f"{pfx}_xbern2_c2", "", "@0*@0*@1*@1", ROOT.RooArgList(p1, p2))
    p = ROOT.RooBernstein(f"{pfx}_bern2", "", mass, ROOT.RooArgList(c0, s1, s2)); keep += [p1, p2, c0, s1, s2, p]
    fit(p, [[0.7, 0.5], [0.95, 0.9], [0.3, 0.2]], (p1, p2)); pdfs.append(p)

ns = ROOT.RooArgSet(mass)
out = {"cat": cat, "n_sideband": nsb, "n_envelope": mp0.getNumPdfs(), "pdfs": []}
lst = ROOT.RooArgList()
for i, p in enumerate(pdfs):
    fsb = sum(p.createIntegral(ns, ROOT.RooFit.NormSet(ns), ROOT.RooFit.Range(rg)).getVal() for rg in ("sb1", "sb2"))
    out["pdfs"].append({"index": i, "name": p.GetName().split("_")[-1], "in_envelope": i < mp0.getNumPdfs(),
                        "norm": nsb / fsb,
                        "pars": {a.GetName(): a.getVal() for a in p.getParameters(ns) if isinstance(a, ROOT.RooRealVar)}})
    lst.add(p)
idx = ROOT.RooCategory(f"pdfindex_hgg_{cat}_13TeV", "")
mp = ROOT.RooMultiPdf(f"CMS_hgg_{cat}_13TeV_bkgshape", "", idx, lst)
wo = ROOT.RooWorkspace("multipdf", "multipdf")
getattr(wo, "import")(mp, ROOT.RooFit.RecycleConflictNodes())
for o in (norm, data, hist):
    getattr(wo, "import")(o)
wo.writeToFile(fout)
print(json.dumps(out))
