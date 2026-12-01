#!/usr/bin/env python3
"""Size of every nuisance in the datacards: per nuisance, its type (lnN = normalisation; shape/param = shape), the processes
it acts on and the range of |kappa - 1| (asymmetric a/b -> the larger side), over all categories and card sets given.
usage: vk_syst_table.py <card dir> [...]"""
import glob, re, sys, collections
rng = collections.defaultdict(lambda: [9e9, 0.0, set(), set(), 0])   # min, max, processes, types, nonempty count
for d in sys.argv[1:]:
    for f in sorted(glob.glob(f"{d}/Datacard_2016-2025_cat*.txt")):
        procs = None
        for l in open(f):
            w = l.split()
            if not w: continue
            if w[0] == "process" and procs is None and not all(x.lstrip("-").isdigit() for x in w[1:]): procs = w[1:]
            if len(w) > 2 and w[1] in ("lnN", "shape", "shapeN2", "lnU", "param") and procs:
                r = rng[w[0]]; r[3].add(w[1])
                for p, v in zip(procs, w[2:]):
                    if v in ("-", "0"): continue
                    try:
                        vals = [float(x) for x in v.split("/")]
                    except ValueError:
                        continue
                    e = max(abs(x - 1) for x in vals) if w[1] in ("lnN", "lnU") else abs(vals[0])
                    r[0] = min(r[0], e); r[1] = max(r[1], e); r[2].add(re.sub(r"_run\d.*", "", p)); r[4] += 1
for k in sorted(rng):
    mn, mx, ps, ts, n = rng[k]
    if n == 0: print(f"EMPTY  {k:32s} {','.join(sorted(ts))}"); continue
    print(f"ACTIVE {k:32s} {','.join(sorted(ts)):5s} {100*mn:6.2f}% - {100*mx:6.2f}%   {','.join(sorted(ps))}")
