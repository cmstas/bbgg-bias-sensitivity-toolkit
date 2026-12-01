import ROOT, glob, json, os, numpy as np, sys
ROOT.gROOT.SetBatch(1); ROOT.gErrorIgnoreLevel = ROOT.kFatal
out = {}
skipped = []
for tag, cat in [(sys.argv[1], c) for c, ci in json.load(open(f"multimass/{sys.argv[1]}/info.json"))["cats"].items() if not ci["lowstat"]]:
    base = f"multimass/{tag}/mu/{cat}"
    info = json.load(open(f"multimass/{tag}/info.json"))["cats"][cat]
    win = info["mu_window_halfwidth"]
    for td in sorted(os.listdir(f"{base}/envelope")):
        tr_name = td.split("_",1)[1]
        if not any(t["name"]==tr_name and t["in_envelope"] for t in info["truths"]): continue
        for rd in sorted(os.listdir(f"{base}/envelope/{td}")):
            rinj = {"r0":0.0}.get(rd)
            rows = []
            for jd in sorted(glob.glob(f"{base}/envelope/{td}/{rd}/j*")):
                j = os.path.basename(jd)
                fe, fs = f"{jd}/fitDiagnostics_fit.root", f"{base}/samefit/{td}/{rd}/{j}/fitDiagnostics_fit.root"
                if not (os.path.exists(fe) and os.path.exists(fs)): continue
                Fe, Fs = ROOT.TFile.Open(fe), ROOT.TFile.Open(fs)
                if not Fe or not Fs or Fe.IsZombie() or Fs.IsZombie(): skipped.append((fe, "open")); continue
                te, ts = Fe.Get("tree_fit_sb"), Fs.Get("tree_fit_sb")
                if not te or not ts: skipped.append((fe, "notree")); continue
                if te.GetEntries()!=ts.GetEntries(): skipped.append((fe, f"entries {te.GetEntries()} vs {ts.GetEntries()}")); continue
                E = [(e.fit_status, e.r, e.rLoErr, e.rHiErr) for e in te]
                S = [(e.fit_status, e.r, e.rLoErr, e.rHiErr) for e in ts]
                rows += list(zip(E,S))
                Fe.Close(); Fs.Close()
            if len(rows) < 200:
                print(f"{tag:8s} {cat:13s} {tr_name:6s} {rd}: only {len(rows)} paired toys, skipped", flush=True); continue
            good = [(e,s) for e,s in rows if e[0]>=0 and s[0]>=0 and abs(e[1])<0.98*win and abs(s[1])<0.98*win and e[2]>0 and s[2]>0]
            re = np.array([e[1] for e,s in good]); rs = np.array([s[1] for e,s in good])
            sig = np.array([0.5*(s[2]+s[3]) for e,s in good])
            d = (re-rs)/sig
            out[f"{tag} {cat} {tr_name} {rd}"] = dict(n=len(rows), n_good=len(good), med_d=float(np.median(d)), mean_d=float(d.mean()), err_mean=float(d.std()/np.sqrt(len(d))), rms_d=float(d.std()),
                                                     med_rs=float(np.median(rs)), med_re=float(np.median(re)), med_sig=float(np.median(sig)))
            o = out[f"{tag} {cat} {tr_name} {rd}"]
            print(f"{tag:8s} {cat:13s} {tr_name:6s} {rd}: n={o['n']} good={o['n_good']}  paired (env-same)/sigma: median {o['med_d']:+.3f} mean {o['mean_d']:+.3f}+-{o['err_mean']:.3f} rms {o['rms_d']:.3f} | med r same {o['med_rs']:+.3f} env {o['med_re']:+.3f} sigma {o['med_sig']:.3f}", flush=True)
json.dump(out, open(sys.argv[2],"w"), indent=1)
print("files skipped:", len(skipped)); [print("  ", *x) for x in skipped[:15]]
