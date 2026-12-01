"""Per category: sideband count (100-120,130-180 only; SR never counted), envelope members. usage: inspect_mass.py <bkg dir>"""
import ROOT, sys, glob, json, os
ROOT.gROOT.SetBatch(True); ROOT.gSystem.Load("libHiggsAnalysisCombinedLimit")
ROOT.RooMsgService.instance().setGlobalKillBelow(ROOT.RooFit.WARNING)
out = {}
for f in sorted(glob.glob(sys.argv[1] + "/CMS-HGG_multipdf_cat*.root")):
    cat = os.path.basename(f)[len("CMS-HGG_multipdf_"):-5]
    w = ROOT.TFile.Open(f).Get("multipdf")
    d = w.data(f"roodataset_data_mass_{cat}")
    nsb = sum(1 for i in range(d.numEntries()) if not (120 <= d.get(i).getRealValue("mass") <= 130))
    mp = w.pdf(f"CMS_hgg_{cat}_13TeV_bkgshape")
    out[cat] = {"n_sideband": nsb, "pdfs": [mp.getPdf(i).GetName().split("_")[-1] for i in range(mp.getNumPdfs())]}
print(json.dumps(out))
