#!/usr/bin/env python3
"""Blinded goodness of fit and F-test reproduction, per category, on SIDEBAND data only (100-120 and 130-180 GeV).
The 120-130 GeV events are removed from the dataset before anything else (dataset.reduce), so no fit, count or
plot can see them. For every member of the category's envelope (RooMultiPdf in the background model file):
  - unbinned fit to the sidebands (Range "lo,hi", as fTest.cpp with MGG_FIT_FULL_RANGE = false);
  - saturated-likelihood (Baker-Cousins) chi2 in 1 GeV bins (--bin-width; the analysis fit is unbinned, so no wider
    bins: with 2 GeV bins one category had p = 0.007 where 1 GeV gives 0.2) over the sidebands, expected
    counts = N_sb x fitted shape; p-value asymptotic and from toys (Poisson(N_sb) events drawn from the fitted shape in
    the sidebands, shape refitted, statistic recomputed with the toy's own count; empty toys skipped; toy values stored).
    This is exactly the statistic of the fixed fTest.cpp (shape GoF, normalisation = observed sideband count);
  - unbinned Anderson-Darling (A2) and Kolmogorov-Smirnov (D) statistics of the sideband events against the fitted
    shape's CDF over the two sidebands, p-values from the same toys (shape refitted per toy);
  - 2NLL + N_par, the quantity fTest/RooMultiPdf use to pick the default function (penalty 0.5 per parameter);
  - F-test steps between consecutive members of a family: 2 dNLL, d.o.f., p = Prob(2 dNLL, d.o.f.);
  - boundary truths: Bernstein members whose stored (fTest) coefficient p has |p| < 0.03 (coefficient p^2 < 1e-3),
    i.e. at the positivity boundary: as truths they bias r even when fitted with themselves (flagged, not removed).
NB: fTest.cpp's own GoF (RooExtendPdf::createChi2 on the unbinned RooDataSet = RooXYChi2Var) returns chi2 = 0, so
its "GOF p > 0.01" requirement never removes a function; the p-values here are the ones that requirement intended.
usage: vk_sideband_gof.py <comb.txt of the full card> <out.json> [--ntoys 300] [--ntoys-high 150] [--chan NAME] [--bin-width 1]"""
import argparse, bisect, json, math, re, sys
import ROOT
ROOT.gROOT.SetBatch(True); ROOT.RooMsgService.instance().setGlobalKillBelow(ROOT.RooFit.FATAL); ROOT.gErrorIgnoreLevel = ROOT.kFatal
ROOT.gSystem.Load("libHiggsAnalysisCombinedLimit")
ap = argparse.ArgumentParser(); ap.add_argument("card"); ap.add_argument("out"); ap.add_argument("--ntoys", type=int, default=300)
ap.add_argument("--ntoys-high", type=int, default=150, help="toys for categories with >= 100 sideband events")
ap.add_argument("--chan", default=None, help="only this channel")
ap.add_argument("--bin-width", type=float, default=1.0, help="chi2 bin width in GeV (default 1)")
a = ap.parse_args()
rng = ROOT.TRandom3(12345)
BW = a.bin_width
EDGES = [100 + BW * i for i in range(int(round(20 / BW)))] + [130 + BW * i for i in range(int(round(50 / BW)))]

GRID = [100 + 0.1 * i for i in range(201)] + [130 + 0.1 * i for i in range(501)]

def edf(pdf, m, data):
    """unbinned Anderson-Darling A2 and Kolmogorov-Smirnov D of the sideband events against the pdf's CDF over the two
    sidebands (100-120, 130-180), CDF by trapezoids on a 0.1 GeV grid"""
    ns = ROOT.RooArgSet(m); v = []
    for g in GRID:
        m.setVal(g); v.append(pdf.getVal(ns))
    cdf = [0.0]
    for i in range(1, len(GRID)):
        dx = GRID[i] - GRID[i - 1]; cdf.append(cdf[-1] + (0.5 * (v[i] + v[i - 1]) * dx if dx < 1 else 0.0))
    tot = cdf[-1]
    xs = sorted(data.get(i).getRealValue(m.GetName()) for i in range(data.numEntries())); n = len(xs); u = []
    for x in xs:
        j = min(max(bisect.bisect_right(GRID, x) - 1, 0), len(GRID) - 2)
        t = (x - GRID[j]) / (GRID[j + 1] - GRID[j]) if GRID[j + 1] - GRID[j] < 1 else 0.0
        u.append(min(max((cdf[j] + t * (cdf[j + 1] - cdf[j])) / tot, 1e-12), 1 - 1e-12))
    ad = -n - sum((2 * i + 1) * (math.log(u[i]) + math.log(1 - u[n - 1 - i])) for i in range(n)) / n
    ks = max(max((i + 1) / n - u[i], u[i] - i / n) for i in range(n))
    return ad, ks

def fit(pdf, data):
    best = None
    for s in (1, 2):
        r = pdf.fitTo(data, ROOT.RooFit.Range("lo,hi"), ROOT.RooFit.Save(True), ROOT.RooFit.PrintLevel(-1), ROOT.RooFit.Minimizer("Minuit2", "minimize"), ROOT.RooFit.Strategy(s))
        if r and (best is None or r.minNll() < best[0]): best = (r.minNll(), r.status())
    return best

def chi2(pdf, m, data, n):
    """Baker-Cousins saturated-likelihood chi2, expected counts normalised to n (the dataset's own sideband count)."""
    ns = ROOT.RooArgSet(m)
    tot = sum(pdf.createIntegral(ns, ROOT.RooFit.NormSet(ns), ROOT.RooFit.Range(g)).getVal() for g in ("lo", "hi"))
    c, nb = 0.0, 0
    for lo in EDGES:
        m.setRange("b", lo, lo + BW)
        e = n * pdf.createIntegral(ns, ROOT.RooFit.NormSet(ns), ROOT.RooFit.Range("b")).getVal() / tot
        o = data.sumEntries(f"mass>={lo}&&mass<{lo+BW}") if data is not None else 0.0
        if e > 0:
            c += 2 * (e - o + (o * math.log(o / e) if o > 0 else 0.0)); nb += 1
    return c, nb

out = {}
card = open(a.card).read()
for chan, src, wsn, pdfn in re.findall(r"(?m)^shapes\s+bkg_mass\s+(\S+)\s+(\S+)\s+(\S+):(\S+)", card):
    if a.chan and chan != a.chan: continue
    f = ROOT.TFile.Open(src); w = f.Get(wsn); m = w.var("mass")
    m.setRange("lo", 100, 120); m.setRange("hi", 130, 180)
    cat = pdfn.replace("CMS_hgg_", "").replace("_13TeV_bkgshape", "")
    sb = w.data(f"roodataset_data_mass_{cat}").reduce("(mass<120)||(mass>130)")   # blinding: SR events removed here
    sb = sb.reduce(ROOT.RooArgSet(m))   # only mass: other (e.g. NaN) columns would empty the fit ranges
    n = sb.numEntries(); mp = w.pdf(pdfn)
    stored = mp.getCurrentIndex()
    res = []
    for i in range(mp.getNumPdfs()):
        pdf = mp.getPdf(i); name = pdf.GetName(); pars = pdf.getParameters(sb); npar = sum(1 for v in pars if not v.isConstant())
        snap = pars.snapshot()
        nll, st = fit(pdf, sb); c, nb = chi2(pdf, m, sb, n); ad, ks = edf(pdf, m, sb)
        fitted = pars.snapshot()
        # boundary truths: Bernstein coefficients enter as p^2 (flashgg PdfModelBuilder), so p ~ 0 is the positivity boundary;
        # a truth sitting there biases r even when fitted with itself (see the review). Use the fTest (stored) values.
        boundary = []
        if "bern" in name:
            G = ROOT.TFile.Open(src); stv = G.Get(wsn)
            for v in pars:
                sv = stv.var(v.GetName())
                if sv and not sv.isConstant() and abs(sv.getVal()) < 0.03: boundary.append(f"{v.GetName().split('_')[-1]}={sv.getVal():.4f}")
            G.Close()
        # toys
        npass, ntoy, tvals = 0, 0, []; nad = nks = 0
        for t in range(a.ntoys if n < 100 else a.ntoys_high):
            pars.assign(fitted)
            ntot = rng.Poisson(n)
            gen = pdf.generate(ROOT.RooArgSet(m), int(round(ntot / max(1e-9, sum(pdf.createIntegral(ROOT.RooArgSet(m), ROOT.RooFit.NormSet(ROOT.RooArgSet(m)), ROOT.RooFit.Range(g)).getVal() for g in ("lo", "hi"))))))
            toy = gen.reduce("(mass<120)||(mass>130)")
            if toy.numEntries() == 0: continue
            fit(pdf, toy)
            ct, _ = chi2(pdf, m, toy, toy.numEntries()); ntoy += 1; tvals.append(ct)
            at, kt = edf(pdf, m, toy); nad += at >= ad; nks += kt >= ks
            if ct >= c: npass += 1
        pars.assign(fitted)
        fam, order = re.match(r".*_(bern|exp|pow|lau)(\d+)$", name).groups()
        res.append(dict(boundary_coeffs=boundary, name=name, family=fam, order=int(order), npar=npar, nll=nll, fit_status=st, twonll_plus_npar=2 * nll + npar,
                        chi2=c, ndf=nb - npar - 1, p_asym=ROOT.TMath.Prob(c, max(1, nb - npar)), p_toys=(npass / ntoy if ntoy else None), ntoys=ntoy, bin_width=BW, ad=ad, ks=ks, p_ad=(nad / ntoy if ntoy else None), p_ks=(nks / ntoy if ntoy else None), toy_chi2=[round(v, 3) for v in tvals]))
    best = min(range(len(res)), key=lambda k: res[k]["twonll_plus_npar"])
    steps = []
    for fam in ("bern", "exp", "pow", "lau"):
        mem = sorted([x for x in res if x["family"] == fam], key=lambda x: x["order"])
        for x, y in zip(mem, mem[1:]):
            d = max(0.0, 2 * (x["nll"] - y["nll"])); dof = y["npar"] - x["npar"]
            steps.append(dict(step=f"{fam}{x['order']}->{fam}{y['order']}", two_dnll=d, dof=dof, p=ROOT.TMath.Prob(d, dof)))
    out[chan] = dict(n_sideband=n, members=res, best_recomputed=res[best]["name"], stored_index=stored, stored=res[stored]["name"], ftest_steps=steps)
    print(f"{chan}: N_sb {n}, stored default {res[stored]['name'].split('_')[-1]}, recomputed best {res[best]['name'].split('_')[-1]}")
    for x in res: print(f"   {x['name'].split('_')[-1]:6s} npar {x['npar']} 2NLL+Npar {x['twonll_plus_npar'] - res[best]['twonll_plus_npar']:+7.2f}  chi2/ndf {x['chi2']:6.1f}/{x['ndf']:<3d} p_asym {x['p_asym']:.3f} p_toys {x['p_toys'] if x['p_toys'] is not None else float('nan'):.3f} ({x['ntoys']}) p_AD {x['p_ad'] if x['p_ad'] is not None else float('nan'):.3f} p_KS {x['p_ks'] if x['p_ks'] is not None else float('nan'):.3f}" + (f"  BOUNDARY TRUTH {x['boundary_coeffs']}" if x['boundary_coeffs'] else ""))
    for s in steps: print(f"   F-test {s['step']:12s} 2dNLL {s['two_dnll']:6.2f} dof {s['dof']} p {s['p']:.3f}")
    f.Close()
json.dump(out, open(a.out, "w"), indent=1)
