#!/usr/bin/env python3
"""Copy toys a..b (1-based, inclusive) of a combine toys file into a new file as toy_1..toy_n, so a chunk of a job's
toys can be fitted on its own. usage: toy_chunk.py <in toys root> <a> <b> <out root>"""
import os, sys
import ROOT
ROOT.gErrorIgnoreLevel = ROOT.kFatal
fin, a, b, fout = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
F = ROOT.TFile.Open(fin); O = ROOT.TFile(fout, "RECREATE"); d = O.mkdir("toys"); d.cd()
for i, k in enumerate(range(a, b + 1), 1):
    ds = F.Get(f"toys/toy_{k}")
    if not ds: print(f"toy_chunk: toy_{k} missing", flush=True); os._exit(1)
    ds.Clone(f"toy_{i}").Write()
O.Close(); print(f"toy_chunk: toys {a}-{b} -> {fout}", flush=True); os._exit(0)
