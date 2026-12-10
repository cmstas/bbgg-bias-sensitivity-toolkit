#!/usr/bin/env python3
"""Merge chunked envelope fits (fitDiagnostics_fit_c<i>.root, toys in chunk order) into the job's fitDiagnostics_fit.root,
so the collectors and the toy-by-toy pairing see one tree per job, in toy order. usage: merge_chunks.py <dir> ..."""
import glob, os, re, sys
import ROOT
ROOT.gErrorIgnoreLevel = ROOT.kFatal
n = 0
for top in sys.argv[1:]:
    for d in sorted({os.path.dirname(f) for f in glob.glob(f"{top}/**/fitDiagnostics_fit_c*.root", recursive=True)}):
        fs = sorted(glob.glob(f"{d}/fitDiagnostics_fit_c*.root"), key=lambda f: int(re.search(r"_c(\d+)\.root$", f).group(1)))
        ch = ROOT.TChain("tree_fit_sb")
        for f in fs: ch.Add(f)
        O = ROOT.TFile(f"{d}/fitDiagnostics_fit.root", "RECREATE"); t = ch.CloneTree(-1, "fast"); t.Write(); O.Close(); n += 1
        print(f"{d}: {len(fs)} chunks, {ch.GetEntries()} toys", flush=True)
print(f"merged {n} job directories", flush=True); os._exit(0)
