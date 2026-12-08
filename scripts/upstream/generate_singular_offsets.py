#!/usr/bin/env python3
"""Freeze singular-offset ISO queries from the pinned C++ reference.

Upstream parameters are base arc lengths, including arbitrary parameters
on collapsed circles; the Rust tests convert these to offset arc length.
"""
import csv
import math
import subprocess
import sys
from pathlib import Path

DATA = Path(__file__).resolve().parents[2] / "tests/data"


def main(runner):
    projections = []
    for curve in [(0, 0, 0, 0, 1, 2, 1),
                  (0, 0, 0, 0, -1, 2, -1),
                  (0.2, -0.1, 0.3, 1, 0.5, 2, 1),
                  (0, 0, 0, 0.5, 0, math.pi, 2)]:
        for q in [(1, 1), (0.5, 1.1), (3, -2), (-0.2, 0.3)]:
            projections.append((*curve, *q))
    intersections = [
        (0, 0, 0, 0, 1, 2, 1, 0.4, 0, math.pi/2, 0, 0, 3, 0),
        (0, 0, 0, 0, 1, 2, 1, 0.3, 0, math.pi/2, 0, 0, 3, 0),
        (0, 0, 0, 0, -1, 2, -1, 0.4, -3, math.pi/2, 0, 0, 3, 0),
        (0, 0, 0, 1, 0.5, 2, 1, -0.2, -3, math.pi/2, 0, 0, 6, 0),
        (0, 0, 0, 0.5, 0, math.pi, 2, -1, 2, 0, 0, 0, 2, 0),
    ]
    rows = [("O", row) for row in projections]+[("X", row) for row in intersections]
    request = "".join(f"{i} {kind} " + " ".join(map(str,row))+"\n"
                      for i,(kind,row) in enumerate(rows))
    result = subprocess.run([runner], input=request, text=True, capture_output=True,
                            check=True, timeout=120)
    outputs = {}
    for line in result.stdout.splitlines():
        if line.startswith("RESULT,"):
            _, i, status, *values = line.split(",")
            if status != "ok" or not all(math.isfinite(float(v)) for v in values):
                raise RuntimeError(f"Reference failure: {line}")
            outputs[int(i)] = values
    with (DATA/"upstream_singular_offset_projection.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["x","y","theta","k","dk","length","offset","qx","qy",
                         "base_s","px","py","distance","ex","ey"])
        for i,row in enumerate(projections):
            writer.writerow([*row,*outputs[i]])
    with (DATA/"upstream_singular_offset_intersections.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["x0","y0","theta0","k0","dk0","length0","offset0",
                         "x1","y1","theta1","k1","dk1","length1","offset1","count","parameter_pairs"])
        for i,row in enumerate(intersections,start=len(projections)):
            result=outputs[i]
            writer.writerow([*row,result[0],";".join(result[1:])])
    print(f"Generated {len(projections)} singular projections and {len(intersections)} intersections")


if __name__ == "__main__":
    main(sys.argv[1])
