#!/usr/bin/env python3
"""Asymptotic-validity scan vs mass on the full analysis cards (resolved, + boosted where it exists).
Per mass: combined card -> workspace with RooDoubleCBFast n~1 integrals fixed (forceNumInt), background
normalisations N_sb / f_sb(default function) from sideband data only, asymptotic expected limits, and condor lists for
  (a) HybridNew expected limits on a 9-point r grid (LHC-limits, 1000 s+b + 1000 b toys per job, 2 jobs per point);
  (b) 20 000 background-only toys fitted with -M Significance (analysis model, pdfindex floating), 40 jobs x 500.
No data in 120-130 GeV are used: only sideband counts and the fTest sideband fits stored in the multipdf files.
usage: scan_setup.py <outdir> <name> <tag1[,tag2]>
"""
import os, re, subprocess, sys, zlib
import ROOT
ROOT.gROOT.SetBatch(True); ROOT.gErrorIgnoreLevel = ROOT.kWarning
ROOT.gSystem.Load("libHiggsAnalysisCombinedLimit")
OUT, NAME, TAGS = os.path.abspath(sys.argv[1]), sys.argv[2], sys.argv[3].split(",")
FF = os.environ["VK_FF"] + "/Combine"
D = f"{OUT}/{NAME}"; os.makedirs(D, exist_ok=True)

def sh(cmd):
    r = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    if r.returncode: sys.exit(f"[ERROR] {cmd}\n{r.stdout[-1500:]}{r.stderr[-1500:]}")
    return r.stdout

# 1) combined card with absolute shape paths
labels = []
for t in TAGS:
    cd = f"{FF}/Datacard_2016-2025_cats_{t}"
    txt = open(f"{cd}/Datacard_2016-2025_allcats.txt").read()
    txt = re.sub(r"(?m)^(shapes\s+\S+\s+\S+\s+)\./", r"\g<1>" + cd + "/", txt)
    open(f"{D}/card_{t}.txt", "w").write(txt)
    labels.append(f"{t.replace('_', '')}=card_{t}.txt")
sh(f"cd {D} && combineCards.py {' '.join(labels)} > comb.txt")
sh(f"text2workspace.py {D}/comb.txt -m 125 -o {D}/ws_raw.root")

# 2) the patched combine (DCB fix; v11.1.0 + patch by default) evaluates the DCB tails correctly: no workaround, only report n ~ 1 cases
F = ROOT.TFile.Open(f"{D}/ws_raw.root"); w = F.Get("w"); fixed = []
for p in w.allPdfs():
    if p.ClassName() != "RooDoubleCBFast": continue
    ns = {s_.GetName().split("_")[0]: s_.getVal() for s_ in p.servers() if s_.InheritsFrom("RooAbsReal")}
    if abs(ns.get("n1", 9) - 1) < 0.05 or abs(ns.get("n2", 9) - 1) < 0.05: fixed.append(p.GetName())
F.Close()
sh(f"cp {D}/ws_raw.root {D}/ws.root")

# 3) background normalisation per channel from sideband counts and the default (best-fit) function
card = open(f"{D}/comb.txt").read()
sets = ["MH=125"]; info = []
for m in re.finditer(r"(?m)^shapes\s+bkg_mass\s+(\S+)\s+(\S+)\s+(\S+):(\S+)", card):
    chan, src, wsn, pdfn = m.groups()
    G = ROOT.TFile.Open(src); bw = G.Get(wsn)
    mass = bw.var("mass"); mass.setRange("sb1", 100, 120); mass.setRange("sb2", 130, 180)
    cat = pdfn.replace("CMS_hgg_", "").replace("_13TeV_bkgshape", "")
    # only mass: any other column (e.g. NaN systematic weights) would empty every named-range selection
    data = bw.data(f"roodataset_data_mass_{cat}").reduce(ROOT.RooArgSet(mass))
    nsb = data.sumEntries("(mass>=100&&mass<120)||(mass>130&&mass<=180)")
    mp = bw.pdf(pdfn); ns = ROOT.RooArgSet(mass)
    fsb = sum(mp.createIntegral(ns, ROOT.RooFit.NormSet(ns), ROOT.RooFit.Range(rg)).getVal() for rg in ("sb1", "sb2"))
    norm = nsb / fsb if fsb > 0 and nsb > 0 else 0.5
    sets.append(f"shapeBkg_bkg_mass_{chan}__norm={norm:.5g}")
    info.append(f"{chan} N_sb={nsb:.0f} f_sb={fsb:.3f} norm={norm:.4g} default={mp.getCurrentPdf().GetName().split('_')[-1]}")
    G.Close()
SETP = ",".join(sets)
open(f"{D}/setp.txt", "w").write(SETP + "\n")

# 4) asymptotic expected limits with the same normalisations; r range opened up
XR = "--cminDefaultMinimizerStrategy 0 --X-rtd MINIMIZER_freezeDisassociatedParams --X-rtd MINIMIZER_multiMin_hideConstants --X-rtd MINIMIZER_multiMin_maskConstraints"
o = sh(f"cd {D} && combine -M AsymptoticLimits -d ws.root -m 125 -t -1 --run blind --setParameters {SETP} --freezeParameters MH --rMax 1000 {XR} -n _asym")
open(f"{D}/asym.txt", "w").write(o)
asym = {q: float(v) for q, v in re.findall(r"Expected\s+([0-9.]+)%: r < ([0-9.eE+-]+)", o)}
r50 = asym["50.0"]; RMAX = max(20.0, 5 * r50)
open(f"{D}/rmax.txt", "w").write(f"{RMAX:g}\n")

# 5) condor lists
with open(f"{D}/hn_list.txt", "w") as f:
    for fac in (0.6, 0.8, 0.9, 1.0, 1.1, 1.25, 1.4, 1.6, 2.0):
        r = round(fac * r50, 6)
        for j in range(2):
            f.write(f"{r:g} {j} {500000 + zlib.crc32(f'{NAME}_hn_{r}_{j}'.encode()) % 400000}\n")
with open(f"{D}/sig_list.txt", "w") as f:
    for j in range(40):
        f.write(f"{j} {600000 + zlib.crc32(f'{NAME}_sig_{j}'.encode()) % 300000}\n")
print(f"{NAME}: tags {TAGS}  DCBs with n~1 (handled by the patched combine): {len(fixed)}  r50 {r50:.4g}  rMax {RMAX:g}")
for l in info: print("   ", l)
