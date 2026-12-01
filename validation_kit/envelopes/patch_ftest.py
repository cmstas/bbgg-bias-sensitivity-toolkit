"""Copy $VK_FF_ORIG/Background (sources only) into $VK_WORK/fixed_envelopes/build/Background and patch fTest.cpp's
getGoodnessOfFit(): saturated (Baker-Cousins) chi2 of the fitted shape on the binned sidebands, p-value from toys
with the same statistic. Builds bin/fTest (patched) and bin/fTestOrig (unpatched, to reproduce the current envelopes)."""
import os, re, shutil, subprocess
SRC = os.environ["VK_FF_ORIG"] + "/Background"
DST = os.environ["VK_WORK"] + "/fixed_envelopes/build/Background"
if os.path.exists(DST): shutil.rmtree(DST)
os.makedirs(DST)
for x in ["makefile", "interface", "src", "dat"]:
    (shutil.copytree if os.path.isdir(f"{SRC}/{x}") else shutil.copy)(f"{SRC}/{x}", f"{DST}/{x}")
os.makedirs(f"{DST}/test")
orig = open(f"{SRC}/test/fTest.cpp").read()
open(f"{DST}/test/fTestOrig.cpp", "w").write(orig)

NEW = r'''// ---------------------------------------------------------------------------------------------------------------
// Goodness of fit, fixed (bbgg bias-test review, Dec 2026).
// The previous version computed RooExtendPdf::createChi2() on the unbinned RooDataSet: that builds a RooXYChi2Var,
// which returns 0 for every pdf, so p = 1 always (and the toy branch compared every toy with that 0): the
// "GOF p > 0.01" requirement never removed a function from the envelope.
// Now: saturated-likelihood (Baker-Cousins) chi2 of the fitted SHAPE on the binned data (binWidth bins; for mgg with
// MGG_FIT_FULL_RANGE = false only the sideband bins, so the blinded window is never used), expected counts = the
// dataset's own count in those bins x the shape's fraction; p-value from toys drawn from the fitted shape, refitted,
// with the same statistic. Valid at any number of events.
// ---------------------------------------------------------------------------------------------------------------
static double saturatedChi2(RooAbsPdf *shape, RooRealVar *mass, RooAbsData *data, int &nbinsUsed, double &nObs){
  bool blindWindow = (!MGG_FIT_FULL_RANGE && fitType == "mgg");
  double lo0 = mass->getMin(), hi0 = mass->getMax(), w = (hi0 - lo0) / nBinsForMass;
  RooArgSet obs(*mass);
  std::vector<double> frac, cnt; double fsum = 0; nObs = 0;
  for (int i = 0; i < nBinsForMass; i++){
    double lo = lo0 + i * w, hi = lo + w;
    if (blindWindow && lo < blind_high - 1e-9 && hi > blind_low + 1e-9) continue;
    mass->setRange("gofbin", lo, hi);
    RooAbsReal *I = shape->createIntegral(obs, RooFit::NormSet(obs), RooFit::Range("gofbin"));
    double f = I->getVal(); delete I;
    double o = data->sumEntries(Form("%s>=%f && %s<%f", mass->GetName(), lo, mass->GetName(), hi));
    frac.push_back(f); cnt.push_back(o); fsum += f; nObs += o;
  }
  double chi2 = 0; nbinsUsed = 0;
  for (size_t i = 0; i < frac.size(); i++){
    double e = (fsum > 0) ? nObs * frac[i] / fsum : 0;
    if (e <= 0) continue;
    chi2 += 2 * (e - cnt[i] + (cnt[i] > 0 ? cnt[i] * TMath::Log(cnt[i] / e) : 0.)); nbinsUsed++;
  }
  return chi2;
}

double getGoodnessOfFit(RooRealVar *mass, RooAbsPdf *mpdf, RooDataSet *data, std::string name){
  const char *range = (!MGG_FIT_FULL_RANGE && fitType == "mgg") ? "SBlow,SBhigh" : "full";
  RooDataSet *blindedData = getBlindedData(data);
  RooDataSet *dataForFit = (!MGG_FIT_FULL_RANGE) ? blindedData : data;
  name += "_gofTest.pdf";
  int ntoys = 500;
  int np = 0;
  RooArgSet *params = mpdf->getParameters(*dataForFit);
  for (RooAbsArg *a : *params){ RooRealVar *v = dynamic_cast<RooRealVar*>(a); if (v && !v->isConstant()) np++; }
  int nb = 0; double nObs = 0;
  double chi2 = saturatedChi2(mpdf, mass, dataForFit, nb, nObs);
  int ndf = nb - np - 1;
  // fraction of the shape inside the bins used, to generate toys over the full range with the right sideband count
  int nbDummy; double nDummy;
  RooArgSet preParams; params->snapshot(preParams);
  RooArgSet obs(*mass);
  double fUsed = 0;
  { bool bw = (!MGG_FIT_FULL_RANGE && fitType == "mgg");
    if (bw) { mass->setRange("gofLo", mass->getMin(), blind_low); mass->setRange("gofHi", blind_high, mass->getMax());
              RooAbsReal *a1 = mpdf->createIntegral(obs, RooFit::NormSet(obs), RooFit::Range("gofLo"));
              RooAbsReal *a2 = mpdf->createIntegral(obs, RooFit::NormSet(obs), RooFit::Range("gofHi"));
              fUsed = a1->getVal() + a2->getVal(); delete a1; delete a2; }
    else fUsed = 1.0; }
  int npass = 0, nt = 0; std::vector<double> toy_chi2;
  for (int itoy = 0; itoy < ntoys && nObs > 0 && fUsed > 0; itoy++){
    params->assignValueOnly(preParams);
    int ntot = RandomGen->Poisson(nObs / fUsed);
    if (ntot <= 0) continue;
    RooDataSet *gen = mpdf->generate(obs, ntot);
    RooDataSet *toy = (!MGG_FIT_FULL_RANGE && fitType == "mgg") ?
        (RooDataSet*)gen->reduce(Form("%s<%f || %s>%f", mass->GetName(), blind_low, mass->GetName(), blind_high)) : (RooDataSet*)gen->Clone();
    if (toy->sumEntries() > 0){
      mpdf->fitTo(*toy, RooFit::Minimizer("Minuit2","minimize"), RooFit::PrintLevel(-1), RooFit::Strategy(1), RooFit::Range(range));
      double ct = saturatedChi2(mpdf, mass, toy, nbDummy, nDummy);
      toy_chi2.push_back(ct); nt++; if (ct >= chi2) npass++;
    }
    delete gen; delete toy;
  }
  params->assignValueOnly(preParams);
  double prob = nt ? (double)npass / nt : 1.0;
  if (!toy_chi2.empty()){
    std::sort(toy_chi2.begin(), toy_chi2.end());
    TCanvas *can = new TCanvas();
    double hmax = std::max(toy_chi2.back(), chi2) * 1.1;
    TH1F toyhist(Form("gofTest_%s", mpdf->GetName()), ";saturated #chi^{2} (sidebands);toys", 50, 0, hmax);
    for (double v : toy_chi2) toyhist.Fill(v);
    toyhist.Draw();
    TArrow lData(chi2, toyhist.GetMaximum(), chi2, 0); lData.SetLineWidth(2); lData.Draw();
    can->SaveAs(name.c_str()); delete can;
  }
  std::cout << "[INFO] GoF (saturated, " << (range) << "): chi2 = " << chi2 << ", bins = " << nb << ", ndf = " << ndf
            << ", p(toys) = " << prob << " (" << nt << " toys), p(asym) = " << TMath::Prob(chi2, std::max(1, ndf)) << std::endl;
  return prob;
}
'''
m = re.search(r"double getGoodnessOfFit\(RooRealVar \*mass, RooAbsPdf \*mpdf, RooDataSet \*data, std::string name\)\{.*?\n  return prob;\n\n\}\n", orig, re.S)
assert m, "function not found"
patched = orig[:m.start()] + NEW + orig[m.end():]
if "#include <algorithm>" not in patched: patched = "#include <algorithm>\n" + patched
open(f"{DST}/test/fTest.cpp", "w").write(patched)
open(f"{DST}/fTest_gof_fix.patch", "w").write(subprocess.run(["diff", "-u", f"{SRC}/test/fTest.cpp", f"{DST}/test/fTest.cpp"], capture_output=True, text=True).stdout)
print("patched; diff lines:", len(open(f"{DST}/fTest_gof_fix.patch").read().splitlines()))
