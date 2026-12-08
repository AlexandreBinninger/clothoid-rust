#!/usr/bin/env python3
"""Generate frozen geometry and biarc outputs from the pinned C++ adapter."""
import csv
import math
import subprocess
import sys
from pathlib import Path

DATA = Path(__file__).resolve().parents[2] / "tests/data"


def cases():
    for curve in [
        (0, 0, 0, 0, 0, 4), (1, 2, 0.6, 0.5, 0, 5),
        (0, 0, 0.3, -0.2, 0.15, 7), (0.3, -0.25, 0.7, -1.4, 0.7, 15),
        (1, 0, 1.2, 0.7, -0.3, 8), (-1, 2, -0.5, 0, -0.6, 6),
    ]:
        for x, y in [(0, 0), (2, 1), (-1, 3), (5, -1)]:
            yield "Q", list(curve) + [x, y, 0.37*curve[-1], 0.2]
    # Standard and quasi-circular projection regions, with either sign,
    # reversed curvature growth, inflections and several complete turns.
    for k, dk, length in [
        (0, 1, 4), (0, -1, 4), (0.5, 0.5, 8), (-4, 0.8, 10),
        (3, -0.5, 6), (4, 0.25, 20), (-4, -0.25, 20),
        (-12, 0.2, 15), (12, 0.2, 15), (-2, 0.7, 25),
    ]:
        for x, y in [(0.4, 0.8), (1.0, 1.0), (-0.5, 0.2), (2., -1.)]:
            yield "Q", [0.2, -0.1, 0.3, k, dk, length, x, y, 0.37*length, 0.2]
    for i in range(-4, 5):
        for j in range(-4, 5):
            yield "B", [0, 0, 0.5*i, 1, 0, 0.5*j]
    yield "I", [0,0,0,0,0,4,2,-1,math.pi/2,0,0,3]
    yield "I", [0,0,0,1,0,math.tau,-2,1,0,0,0,4]
    yield "I", [0,0,0,-0.1,0.2,4,1,-1,math.pi/2,0.2,-0.1,3]
    yield "I", [0,0,0,0.1,0.2,4,0,3,0,0.1,0.2,4]
    # Transverse hits and disjoint pairs with rapidly varying curvature.
    for k, dk, length in [(0, 0.8, 7), (-0.9, 0.8, 8), (3, 0.4, 9), (-3, -0.4, 9)]:
        for x, y, th, kk, dd, ll in [
            (0.3, -0.9, 1.4, -0.2, 0.15, 5),
            (-0.7, 0.4, 0.2, 0.6, -0.2, 6),
            (0.2, 0.6, -0.8, -1.0, 0.4, 7),
            (3., 3., 0.2, 0.5, 0.2, 4),
        ]:
            yield "I", [0, 0, 0.2, k, dk, length, x, y, th, kk, dd, ll]

    # Regular ISO offsets. Include negative speed (the offset tangent is
    # reversed), inflections, arcs, and both signs of offset distance.
    for curve, offset in [
        ((0, 0, 0.2, 0., 0., 4.), 0.5),
        ((1, 0, 0.3, 0.5, 0., 4.), -0.4),
        ((1, 0, 0.3, 0.5, 0., 4.), 3.),
        ((0, 0, 0.3, -0.2, 0.15, 7.), 0.3),
        ((0, 0, 0.3, -0.2, 0.15, 7.), -0.4),
        ((0.2, -0.1, 0.3, 1., 0.2, 5.), 1.5),
        ((0.2, -0.1, 0.3, -1., -0.2, 5.), -1.5),
        ((0.3, -0.25, 0.7, -1.4, 0.7, 15.), -0.2),
    ]:
        for x, y in [(0.4, 0.8), (2., 1.), (-1., 3.), (5., -1.)]:
            yield "O", list(curve) + [offset, x, y]

    for a, d in [
        ((0,0,0.2,-0.2,0.3,5), 0.25),
        ((0,0,0.2,-0.2,0.3,5), -0.3),
        ((0,0,0.2,1.,0.2,5), 1.5),
        ((0,0,0.2,-1.,-0.2,5), -1.5),
    ]:
        for b, e in [
            ((0.3,-0.9,1.4,-0.2,0.15,5), 0.2),
            ((-0.7,0.4,0.2,0.6,-0.2,6), -0.3),
            ((0.2,0.6,-0.8,-1.,0.4,7), 0.),
            ((3.,3.,0.2,0.5,0.2,4), 0.1),
        ]:
            yield "X", list(a) + [d] + list(b) + [e]


def main(runner):
    rows = list(cases())
    request = "".join(f"{i} {kind} " + " ".join(map(str, row)) + "\n"
                      for i, (kind, row) in enumerate(rows))
    result = subprocess.run([runner], input=request, text=True, capture_output=True,
                            check=True, timeout=120)
    outputs = {}
    for line in result.stdout.splitlines():
        if line.startswith("RESULT,"):
            _, index, *values = line.split(",")
            outputs[int(index)] = values
    if len(outputs) != len(rows):
        raise RuntimeError("Incomplete geometry comparison output")
    schemas = {
        "Q": ("upstream_geometry.csv", ["x0","y0","theta","k","dk","length","qx","qy","s","d"],
              ["xmin","ymin","xmax","ymax","projection_s","projection_x","projection_y","distance","offset_x","offset_y"]),
        "B": ("upstream_biarc.csv", ["x0","y0","theta0","x1","y1","theta1"],
              ["length","length0","length1","kappa0","kappa1"]),
        "O": ("upstream_offset_projection.csv", ["x0","y0","theta","k","dk","length","offset","qx","qy"],
              ["base_s","projection_x","projection_y","distance","evaluated_x","evaluated_y"]),
        "X": ("upstream_offset_intersections.csv", ["x0","y0","theta0","k0","dk0","length0","offset0","x1","y1","theta1","k1","dk1","length1","offset1"],
              ["count","parameter_pairs"]),
        "I": ("upstream_intersections.csv", ["x0","y0","theta0","k0","dk0","length0","x1","y1","theta1","k1","dk1","length1"],
              ["count","parameter_pairs"]),
    }
    for kind, (name, inputs, cols) in schemas.items():
        count = failed = 0
        with (DATA/name).open("w", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(inputs+["status"]+cols)
            for i, (typ,row) in enumerate(rows):
                if typ!=kind: continue
                out=outputs[i]
                if out[0]=="ok" and not all(math.isfinite(float(v)) for v in out[1:]):
                    out=["error"]
                if out[0]!="ok":
                    failed+=1
                    out=["error"]+[""]*len(cols)
                elif kind in ("I", "X"):
                    out=out[:2]+[";".join(f"{s}:{t}" for s,t in zip(out[2::2],out[3::2]))]
                writer.writerow(row+out)
                count+=1
        print(f"{name}: {count} cases, {failed} upstream failures")


if __name__ == "__main__":
    main(sys.argv[1])
