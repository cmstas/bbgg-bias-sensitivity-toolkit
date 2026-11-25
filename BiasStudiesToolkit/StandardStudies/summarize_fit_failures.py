#!/usr/bin/env python3
"""Per-combination table of failed fits, toys at the window edges, toys in the
pull plot and median pull, plus how many RooFit pdf evaluation errors each
category produced in the fit log. Reads every bias_plots_*/pull_summary.json
under each run directory and the matching combine_fit_<name>.log beside it.

Usage: summarize_fit_failures.py LABEL=RUN_DIR [LABEL=RUN_DIR ...] [--match SUBSTR] [--md out.md]
"""
import argparse
import collections
import glob
import json
import os
import re

EVAL_RE = re.compile(r"logEvalError\(([^)]*)\)")


def eval_errors(log):
    c = collections.Counter()
    if os.path.exists(log):
        with open(log, errors="replace") as f:
            for line in f:
                for m in EVAL_RE.finditer(line):
                    c[m.group(1) or "(untagged)"] += 1
    return c


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("runs", nargs="+", help="LABEL=RUN_DIR")
    ap.add_argument("--match", default="", help="only combinations whose name contains this")
    ap.add_argument("--md", default=None)
    a = ap.parse_args()
    head = "| run | combination | r_inj | window | failed | at rMin | at rMax | in pull plot | median_pull_fixed | pdf eval errors (by category) |"
    lines = [head, "|" + "---|" * 10]
    for spec in a.runs:
        label, run = spec.split("=", 1)
        for p in sorted(glob.glob(os.path.join(run, "bias_plots_*", "pull_summary.json"))):
            for e in json.load(open(p)):
                name = e["category"]
                if a.match not in name:
                    continue
                ev = eval_errors(os.path.join(run, f"combine_fit_{name}.log"))
                evs = ", ".join(f"{k}: {v}" for k, v in ev.most_common()) or "none"
                combo = f"{name.split('_')[0]} {e['truth_func']} → {e['fit_func']}"
                lines.append(f"| {label} | {combo} | {e['r_truth']:g} | [{e['r_min']:g}, {e['r_max']:g}] | "
                             f"{e['n_failed']} | {e['n_at_rmin']} | {e['n_at_rmax']} | {e['n_toys']} | "
                             f"{e.get('median_pull_fixed', float('nan')):+.3f} | {evs} |")
    out = "\n".join(lines)
    print(out)
    if a.md:
        open(a.md, "w").write(out + "\n")


if __name__ == "__main__":
    main()
