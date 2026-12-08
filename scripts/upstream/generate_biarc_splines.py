#!/usr/bin/env python3
"""Compare optimized Rust waypoint headings using pinned C++ biarc geometry.

The C++ library does not contain the paper's optimizer. This is a geometry
comparison at fixed tangent poses, not an optimizer-to-optimizer comparison.
"""
import csv
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def main(runner):
    result = subprocess.run(
        ["cargo", "run", "--offline", "--locked", "--quiet", "--example",
         "fit_biarc_optimized", "--", "--reference"],
        cwd=ROOT, check=True, text=True, capture_output=True,
    )
    groups = defaultdict(list)
    for line in result.stdout.splitlines():
        objective, *pose = line.split(",")
        groups[objective].append(pose)
    rows = [(target, a+b) for target, poses in groups.items()
            for a, b in zip(poses, poses[1:])]
    request = "".join(f"{i} B " + " ".join(pose) + "\n"
                      for i, (_, pose) in enumerate(rows))
    result = subprocess.run([runner], input=request, text=True, capture_output=True,
                            check=True, timeout=120)
    outputs = {}
    for line in result.stdout.splitlines():
        if line.startswith("RESULT,"):
            _, i, status, *data = line.split(",")
            if status != "ok":
                raise RuntimeError(f"C++ biarc evaluation failed: {line}")
            outputs[int(i)] = data
    with (ROOT/"tests/data/upstream_biarc_optimized_geometry.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["objective", "x0", "y0", "theta0", "x1", "y1", "theta1",
                         "length", "length0", "length1", "kappa0", "kappa1"])
        for i, (target, pose) in enumerate(rows):
            writer.writerow([target]+pose+outputs[i])
    print(f"Generated {len(rows)} fixed-heading C++ biarc comparisons")


if __name__ == "__main__":
    main(sys.argv[1])
