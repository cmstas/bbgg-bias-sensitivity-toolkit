#!/usr/bin/env python3
"""Leave-one-out envelopes for the combined-card mu-bias test.
For every envelope category c and member k: a copy of c's multipdf file whose RooMultiPdf lacks k (same names for
pdfindex, multipdf, norm and data), the combined analysis card pointing to it, and its workspace.
Toys: those of the combined test whose truth has c = k and the other categories at default (same ID, J, SEED, so the
regenerated toys are identical and can be compared one by one with the full-envelope fit).
usage: loo_build.py <multimass dir> <combmu/MASS dir>
"""
import json, os, re, subprocess, sys
import ROOT
ROOT.gROOT.SetBatch(1); ROOT.RooMsgService.instance().setGlobalKillBelow(ROOT.RooFit.WARNING)
MMD, CMD = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
L = f"{CMD}/loo"; os.makedirs(L, exist_ok=True)
info = json.load(open(f"{MMD}/info.json")); meta = json.load(open(f"{CMD}/meta.json"))
card = open(f"{MMD}/ws/allcats.txt").read()

def sh(cmd):
    r = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    if r.returncode: sys.exit(f"[ERROR] {cmd}\n{r.stdout[-1500:]}{r.stderr[-1500:]}")

envcats = [c for c, ci in info["cats"].items() if not ci["lowstat"] and len([t for t in ci["truths"] if t["in_envelope"]]) > 1]
seeds = {}
for l in open(f"{CMD}/list_500.txt"):
    i, j, s = l.split(); seeds.setdefault(i, []).append((j, s))
clist, lmeta = [], []
for c in envcats:
    # the multipdf file used by the analysis card for this category
    m = re.search(rf"(?m)^shapes\s+bkg_mass\s+(\S*{c})\s+(\S+)\s+(\S+):(\S+)", card)
    chan, src, wsname, pdfname = m.group(1), m.group(2), m.group(3), m.group(4)
    f = ROOT.TFile(src); w = f.Get(wsname)
    mp = w.pdf(pdfname); idx = w.cat(f"pdfindex_hgg_{c}_13TeV"); default = idx.getIndex()
    members = [mp.getPdf(i) for i in range(mp.getNumPdfs())]
    names = [re.sub(r".*_(bern|exp|pow|lau)(\d+)$", r"\1\2", p.GetName()) for p in members]
    for k, kname in enumerate(names):
        tag = f"{c}-no{kname}"
        out = f"{L}/multipdf_{tag}.root"
        nw = ROOT.RooWorkspace(wsname, wsname)
        keep = ROOT.RooArgList()
        for i, p in enumerate(members):
            if i != k: keep.add(p)
        newidx = ROOT.RooCategory(f"pdfindex_hgg_{c}_13TeV", "")
        newmp = ROOT.RooMultiPdf(pdfname, "envelope without " + kname, newidx, keep)
        start = [i for i in range(len(members)) if i != k].index(default) if default != k else 0
        newidx.setIndex(start)
        getattr(nw, "import")(newmp, ROOT.RooFit.RecycleConflictNodes())
        getattr(nw, "import")(w.var(f"{pdfname}_norm"))
        for d in w.allData():
            getattr(nw, "import")(d)
        nw.writeToFile(out)
        # data_obs follows only if it is in the background file (a binned data_obs has a file of its own)
        txt = re.sub(rf"(?m)^(shapes\s+(?:bkg_mass|data_obs)\s+{re.escape(chan)}\s+){re.escape(src)}(?=\s)", lambda mm: mm.group(1) + out, card)
        open(f"{L}/card_{tag}.txt", "w").write(txt)
        sh(f"text2workspace.py {L}/card_{tag}.txt -m 125 -o {L}/fit_{tag}.root")
        # toys: config with c = kname, others default
        want = dict(meta["default"]); want[c] = kname
        ids = [x["id"] for x in meta["configs"] if x["truths"] == want and x["label"] in ("default", f"{c}={kname}")]
        if len(ids) != 3: sys.exit(f"[ERROR] {tag}: toy configs {ids}")
        for ID in ids:
            for j, s in seeds[ID]:
                clist.append(f"{ID} {j} {s} {tag}")
        lmeta.append(dict(tag=tag, cat=c, left_out=kname, ids=ids, n_members_left=len(members) - 1))
        print(tag, "members left", [n for i, n in enumerate(names) if i != k], "start index", start, flush=True)
open(f"{L}/condor_list.txt", "w").write("\n".join(clist) + "\n")
json.dump(lmeta, open(f"{L}/meta.json", "w"), indent=1)
print("leave-one-out fits", len(lmeta), "jobs", len(clist))
