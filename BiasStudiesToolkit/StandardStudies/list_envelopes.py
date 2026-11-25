#!/usr/bin/env python3
"""Print '<category> <function tag> <pdfindex>' for every function in every
category's background RooMultiPdf of a combined workspace (text2workspace
output). Tags as in resolve_pdfindex_legs.py (bern1, exp3, ...).

Usage: list_envelopes.py <Datacard.root>
"""
import re
import sys

import ROOT

ROOT.gErrorIgnoreLevel = ROOT.kError
f = ROOT.TFile(sys.argv[1])
w = f.Get("w")
for p in ROOT.RooArgList(w.allPdfs()):
    if p.ClassName() != "RooMultiPdf":
        continue
    m = re.search(r"(cat\d+\w*?)$", p.GetName().replace("shapeBkg_bkg_mass_", ""))
    cat = m.group(1) if m else p.GetName()
    for i in range(p.getNumPdfs()):
        name = p.getPdf(i).GetName().lower()
        t = re.search(r"(?:^|_)(bern|exp|pow|lau)(\d+)(?:_|$)", name)
        tag = t.group(1) + t.group(2) if t else ("bern1" if "flat0" in name else "unknown")
        print(cat, tag, i)
