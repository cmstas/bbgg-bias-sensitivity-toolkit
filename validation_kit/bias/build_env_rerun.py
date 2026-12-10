#!/usr/bin/env python3
"""Rerun of the round-1 envelope fits (the FitDiagnostics ones segfaulted): from <mass>_p/pcjobs.txt, the envelope job
lines with the same generation (seed, toys, injection) and r window, fitted with MultiDimFit --algo singles and converted
to tree_fit_sb. Categories in --chunks cat=n are split into n jobs per original job, each fitting a slice of the same toys
(merge with merge_chunks.py). Writes <mass>_penv/pcjobs.txt and ids.txt.
usage: build_env_rerun.py <multimass dir> <mass> [cat=nchunks ...]"""
import os, re, sys
MM, N = sys.argv[1], sys.argv[2]; CH = dict((a.split("=")[0], int(a.split("=")[1])) for a in sys.argv[3:])
XRTD = ("--X-rtd MINIMIZER_freezeDisassociatedParams --X-rtd MINIMIZER_multiMin_hideConstants "
        "--X-rtd MINIMIZER_multiMin_maskConstraints --X-rtd MINIMIZER_multiMin_maskChannels=2 --X-rtd ADDNLL_RECURSIVE=1")
src = [l.rstrip("\n") for l in open(f"{MM}/{N}_p/pcjobs.txt") if "/envelope/" in l]
out = []
pat = re.compile(r"combine -M FitDiagnostics (.*?) --skipBOnlyFit (.*?) -n _fit > fit\.log 2>&1")
for l in src:
    m = pat.search(l); assert m, l[:200]
    s = re.search(r" -s (\d+) ", m.group(1)).group(1); nt = int(re.search(r" -t (\d+) ", m.group(1)).group(1))
    cat = re.search(r"/mu/(cat\w+)/envelope/", l).group(1); nc = CH.get(cat, 1)
    args = f"{m.group(1)} {m.group(2)} {XRTD}"
    if nc == 1:
        fit = (f"combine -M MultiDimFit --algo singles {args} -n _fit > fit.log 2>&1 ; "
               f"python3 $VK_JOBDIR/mdf_to_fitdiag.py higgsCombine_fit.MultiDimFit.mH125.{s}.root {nt} fitDiagnostics_fit.root >> fit.log 2>&1")
        out.append(l[:m.start()] + fit + l[m.end():])
    else:
        step = -(-nt // nc)
        for c in range(nc):
            a, b = c * step + 1, min(nt, (c + 1) * step)
            if a > b: break
            T = f"higgsCombine_gen.GenerateOnly.mH125.{s}.root"
            a2 = args.replace(f"--toysFile {T}", f"--toysFile toys_c{c}.root").replace(f" -t {nt} ", f" -t {b - a + 1} ")
            fit = (f"python3 $VK_JOBDIR/toy_chunk.py {T} {a} {b} toys_c{c}.root > chunk_c{c}.log 2>&1 && "
                   f"combine -M MultiDimFit --algo singles {a2} -n _fit_c{c} > fit_c{c}.log 2>&1 ; "
                   f"python3 $VK_JOBDIR/mdf_to_fitdiag.py higgsCombine_fit_c{c}.MultiDimFit.mH125.{s}.root {b - a + 1} fitDiagnostics_fit_c{c}.root >> fit_c{c}.log 2>&1")
            out.append(l[:m.start()] + fit + l[m.end():])
O = f"{MM}/{N}_penv"; os.makedirs(f"{O}/logs", exist_ok=True)
open(f"{O}/pcjobs.txt", "w").write("\n".join(out) + "\n"); open(f"{O}/ids.txt", "w").write("\n".join(map(str, range(len(out)))) + "\n")
print(f"{N}: {len(src)} envelope jobs -> {len(out)} condor jobs ({', '.join(f'{k} x{v}' for k, v in CH.items()) or 'no chunks'})")
