#!/usr/bin/env python3
"""Copy a combine --saveWorkspace output with every pdfindex category made
non-constant (in the workspace and in its MultiDimFit snapshot).

Why: an initial fit with --freezeParameters pdfindex_X (to fit the data with a
chosen truth function) saves pdfindex_X as constant, and combine's
--floatParameters does not unfreeze categories. An envelope fit started from
that workspace would then never switch function in X, i.e. it would silently be
a fixed fit. The fixed fits freeze every pdfindex explicitly, so they can use
either file.

Usage: unfreeze_pdfindex.py <in.root> <out.root>
"""
import sys

import ROOT

ROOT.gErrorIgnoreLevel = ROOT.kError
fin = ROOT.TFile(sys.argv[1])
w = fin.Get("w")
for c in ROOT.RooArgList(w.allCats()):
    if c.GetName().startswith("pdfindex") and c.isConstant():
        c.setConstant(False)
        print("unfroze", c.GetName(), "at index", c.getIndex())
snap = w.getSnapshot("MultiDimFit")
for c in ROOT.RooArgList(snap):
    if c.GetName().startswith("pdfindex") and c.isConstant():
        c.setConstant(False)
fout = ROOT.TFile(sys.argv[2], "RECREATE")
w.Write("w")
fout.Close()

# check: nothing constant after reloading the snapshot
f2 = ROOT.TFile(sys.argv[2])
w2 = f2.Get("w")
w2.loadSnapshot("MultiDimFit")
bad = [c.GetName() for c in ROOT.RooArgList(w2.allCats()) if c.GetName().startswith("pdfindex") and c.isConstant()]
if bad:
    sys.exit("[ERROR] still constant: " + ",".join(bad))
