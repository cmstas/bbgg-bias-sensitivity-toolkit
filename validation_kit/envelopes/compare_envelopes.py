#!/usr/bin/env python3
"""Envelope members and default function, original vs fixed-fTest background models, per category.
usage: compare_envelopes.py <original Combine dir> <fixed Combine dir>"""
import ROOT, glob, sys
ROOT.gROOT.SetBatch(1); ROOT.gErrorIgnoreLevel = ROOT.kFatal; ROOT.gSystem.Load("libHiggsAnalysisCombinedLimit")
ORIG, NEW = sys.argv[1], sys.argv[2]
def members(fn, cat):
    f = ROOT.TFile.Open(fn); w = f.Get("multipdf"); mp = w.pdf(f"CMS_hgg_{cat}_13TeV_bkgshape")
    out = ([mp.getPdf(i).GetName().split("_")[-1] for i in range(mp.getNumPdfs())], mp.getPdf(mp.getCurrentIndex()).GetName().split("_")[-1])
    f.Close(); return out
print("=== fixed-fTest envelopes vs the original ones")
for fn in sorted(glob.glob(f"{NEW}/Models_*/background/CMS-HGG_multipdf_*.root")):
    tag = fn.split("/")[-3].replace("Models_", ""); cat = fn.split("_")[-1].replace(".root", "")
    a = members(f"{ORIG}/Models_{tag}/background/CMS-HGG_multipdf_{cat}.root", cat); b = members(fn, cat)
    print(f"  {tag:16s} {cat:13s} " + ("same: " + ",".join(a[0]) + f" [{a[1]}]" if a == b else
          f"CHANGED: {','.join(a[0])} [{a[1]}] -> {','.join(b[0])} [{b[1]}]  removed {sorted(set(a[0]) - set(b[0]))} added {sorted(set(b[0]) - set(a[0]))}"))
