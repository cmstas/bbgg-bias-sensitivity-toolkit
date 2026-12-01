"""mu jobs (true-function fits) for the categories with < 10 sideband events, same conventions as the other mu jobs.
Output layout: multimass/<TAG>/mu/<cat>/samefit/t0_bern1/r<i>/j<j>, unpacked into multimass/<TAG>_lsmu."""
import json, os, zlib
import sys, math
B = os.environ.get("VK_WORK", "/home/users/mmasciov/bbgg_bias_review") + "/multimass"
# B2G low-yield check: VK_BKGSCALE=10 generates the toys with the background normalisation x10 (signal unchanged);
# the fit window widens by sqrt(scale); outputs go to <TAG>_lsmu_x<scale>
SCALE = float(os.environ.get("VK_BKGSCALE", "1")); SUF = "" if SCALE == 1 else f"_x{SCALE:g}"
# usage: lsmu_setup.py TAG [TAG ...]: every category with < 10 sideband events (info.json "lowstat") of each multimass TAG
for TAG, CATS in [(t, [c for c, ci in json.load(open(f"{B}/{t}/info.json"))["cats"].items() if ci["lowstat"]]) for t in sys.argv[1:]]:
    info = json.load(open(f"{B}/{TAG}/info.json")); RC = info["rexp_comb"]; lines = []
    for cat in CATS:
        ci = info["cats"][cat]; assert ci["lowstat"], cat
        t = ci["truths"][0]; N = t["norm"] * SCALE; W = 2.5 * ci["rexp_cat"] * math.sqrt(SCALE)
        P, NORM = f"pdfindex_hgg_{cat}_13TeV", f"shapeBkg_bkg_mass_{cat}__norm"
        # scaled test: start the floating normalisation at the scaled value and open its range (the card caps it at 3x nominal)
        GENRANGE = "" if SCALE == 1 else f" --setParameterRanges {NORM}=0,{max(50.0, 5 * N):g}"
        FITNORM = "" if SCALE == 1 else f",{NORM}={N:g} --setParameterRanges {NORM}=0,{max(50.0, 5 * N):g}"
        for ri, r in enumerate((0.0, RC, 3 * RC)):
            for j in range(2):
                s = 100000 + zlib.crc32(f"lsmu{SUF}_{TAG}_{cat}_{ri}_{j}".encode()) % 800000
                D = f"{B}/{TAG}/mu{SUF}/{cat}/samefit/t0_bern1/r{ri}/j{j}"
                T = f"higgsCombine_gen.GenerateOnly.mH125.{s}.root"
                lines.append(f"mkdir -p {D} && cd {D} && combine -M GenerateOnly -d {B}/{TAG}/ws/gen_{cat}.root -m 125 "
                             f"--setParameters MH=125,{P}=0,{NORM}={N} --freezeParameters MH,{P}{GENRANGE} --expectSignal {r:g} -t 500 -s {s} --saveToys -n _gen > gen.log 2>&1 && "
                             f"combine -M FitDiagnostics -d {B}/{TAG}/ws/{cat}.root -m 125 -t 500 -s {s} --toysFile {T} --setParameters MH=125,{P}=0{FITNORM} --freezeParameters MH,{P} "
                             f"--skipBOnlyFit --cminDefaultMinimizerStrategy 0 --robustFit 1 --rMin {r - W:g} --rMax {r + W:g} -n _fit > fit.log 2>&1 ; echo done {D}\n")
    O = f"{B}/{TAG}_lsmu{SUF}"; os.makedirs(f"{O}/logs", exist_ok=True)
    open(f"{O}/pcjobs.txt", "w").writelines(lines)
    open(f"{O}/ids.txt", "w").write("\n".join(str(i) for i in range(len(lines))) + "\n")
    json.dump(dict(info, lsmu_cats=CATS, bkg_scale=SCALE), open(f"{O}/info.json", "w"), indent=1)
    print(TAG, f"low-stat mu jobs (background x{SCALE:g}):", len(lines))
