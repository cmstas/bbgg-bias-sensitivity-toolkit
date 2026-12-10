#!/usr/bin/env python3
"""Write a FitDiagnostics-style tree_fit_sb (r, rLoErr, rHiErr, rErr, fit_status, one entry per toy, in toy order) from
a MultiDimFit --algo singles output, so the collectors read envelope fits made with MultiDimFit unchanged.
FitDiagnostics crashes (segfault after "FCN function has zero parameters") when a RooMultiPdf index floats; MultiDimFit
does not. A toy without a best-fit entry gets fit_status -1; a missing crossing gets a negative error.
usage: mdf_to_fitdiag.py <higgsCombine*.MultiDimFit*.root> <toys> <out fitDiagnostics_fit.root>"""
import os, sys, math
from array import array
import ROOT
ROOT.gErrorIgnoreLevel = ROOT.kFatal
fin, nt, fout = sys.argv[1], int(sys.argv[2]), sys.argv[3]
best, lo, hi = {}, {}, {}
F = ROOT.TFile.Open(fin) if os.path.exists(fin) else None
t = F.Get("limit") if F else None
if t:
    for i in range(t.GetEntries()):
        t.GetEntry(i); q, k, r = t.quantileExpected, int(t.iToy), float(t.r)
        if not math.isfinite(r): continue
        if abs(q + 1) < 1e-3: best[k] = r
        elif abs(q + 0.32) < 1e-3: lo[k] = r
        elif abs(q - 0.32) < 1e-3: hi[k] = r
O = ROOT.TFile(fout, "RECREATE"); T = ROOT.TTree("tree_fit_sb", "fit_sb from MultiDimFit singles")
b = {n: array("d", [0.]) for n in ("r", "rLoErr", "rHiErr", "rErr")}; fs = array("i", [0]); it = array("i", [0])
for n, a in b.items(): T.Branch(n, a, f"{n}/D")
T.Branch("fit_status", fs, "fit_status/I"); T.Branch("iToy", it, "iToy/I")
nok = 0
for k in range(1, nt + 1):
    it[0] = k
    if k in best:
        r = best[k]; el = r - lo[k] if k in lo and lo[k] < r else -1.; eh = hi[k] - r if k in hi and hi[k] > r else -1.
        pos = [e for e in (el, eh) if e > 0]
        b["r"][0], b["rLoErr"][0], b["rHiErr"][0], b["rErr"][0], fs[0] = r, el, eh, (sum(pos) / len(pos) if pos else -1.), 0; nok += 1
    else:
        b["r"][0], b["rLoErr"][0], b["rHiErr"][0], b["rErr"][0], fs[0] = 0., -1., -1., -1., -1
    T.Fill()
O.Write(); O.Close()
print(f"mdf_to_fitdiag: {nok}/{nt} toys with a best fit", flush=True)
os._exit(0 if nok else 2)
