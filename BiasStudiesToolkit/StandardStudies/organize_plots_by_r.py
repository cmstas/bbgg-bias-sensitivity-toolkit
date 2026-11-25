#!/usr/bin/env python3
"""Move the pull plots in each bias_plots_* directory into one subdirectory
per injected r: bias_plots_X/pull_..._r0.png -> bias_plots_X/r0/pull_..._r0.png.
pull_summary.json (and .core_range_cache.json) stay where they are, so
make_median_tables.py and later plotting are unaffected. Safe to rerun: plots
already in an r<value>/ subdirectory are left alone, new top-level ones are moved.

Usage: organize_plots_by_r.py <run_dir> [<run_dir> ...]
"""
import glob
import os
import re
import sys

R_RE = re.compile(r"_r(-?[0-9.]+)\.png$")


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    for run_dir in sys.argv[1:]:
        for d in sorted(glob.glob(os.path.join(run_dir, "bias_plots_*"))):
            if not os.path.isdir(d):
                continue
            moved = {}
            for png in sorted(glob.glob(os.path.join(d, "*.png"))):
                m = R_RE.search(os.path.basename(png))
                if not m:
                    print(f"[SKIP] no _r<value>.png suffix: {png}")
                    continue
                sub = os.path.join(d, f"r{m.group(1)}")
                os.makedirs(sub, exist_ok=True)
                dest = os.path.join(sub, os.path.basename(png))
                os.replace(png, dest)
                moved[sub] = moved.get(sub, 0) + 1
            for sub, n in sorted(moved.items()):
                print(f"{n:3d} -> {sub}")


if __name__ == "__main__":
    main()
