#!/usr/bin/env python3
"""Generate comparison CSVs by calling the pinned upstream C++ runner."""
import csv
import math
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "tests/data"


def path_end(start, lengths, curvatures):
    """Independent composite integration of prescribed curvature profiles."""
    x, y, theta, _ = start
    for length, k0, k1 in zip(lengths, curvatures, curvatures[1:]):
        n = 2048
        phase = [theta + length*(k0*j/n + 0.5*(k1-k0)*(j/n)**2)
                 for j in range(n+1)]
        weights = [1 if j in (0,n) else (4 if j%2 else 2) for j in range(n+1)]
        x += length/(3*n)*math.fsum(w*math.cos(t) for w,t in zip(weights,phase))
        y += length/(3*n)*math.fsum(w*math.sin(t) for w,t in zip(weights,phase))
        theta += 0.5*length*(k0+k1)
    return x,y,theta,curvatures[-1]


def cases():
    with (DATA / "fresnel.csv").open() as f:
        for row in csv.DictReader(f):
            yield "F", [float(row[n]) for n in ("a", "b", "c")]
    for i in range(-8, 9):
        for j in range(-8, 9):
            # Deliberately include the angle branch boundary.
            yield "G", [0, 0, i * math.pi / 8, 1, 0, j * math.pi / 8]
    for a, b in [(-math.pi+0.01, math.pi-0.01),
                 (math.pi-1e-5, -math.pi+1e-5),
                 (0.1, -0.7), (2.4, -1.5)]:
        yield "G", [2, -3, a+0.4, 2+3*math.cos(0.4), -3+3*math.sin(0.4), b+0.4]
    # The Rust three-arc solver follows upstream's outer-length and
    # midpoint parameterization; compare lengths and join curvatures.
    for start, end in [
        ((0, 0, 0, 0), (1, 0, 0, 0)),
        ((0, 0, 0, 0), (2, 1, math.pi/4, 0)),
        ((0, 0, -0.4, 0.2), (1, 0, 0.6, -0.2)),
        ((0, 0, 0.5, 0), (1, 0, -0.5, 0)),
        ((0, 0, 0, 0.5), (2, 2, math.pi/2, 0.5)),
        ((-1, 0, -2, math.sin(2)), (1, 0, 2, math.sin(2))),
        ((1, -2, 0.3, -0.2), (4, 1, 1.3, 0.4)),
    ]:
        for kind in ("H", "T", "L"):
            yield kind, list(start + end)
        for max_turn, max_divergence in [(0.8,0.1),(2.,0.3),(9.,2.)]:
            yield "D", list(start + end) + [max_turn,max_divergence]
        chord = math.hypot(end[0]-start[0],end[1]-start[1])
        for s0,s1 in [(0.25,0.2),(0.125,1/3),(0.8,0.6)]:
            yield "R", list(start + end) + [chord*s0,chord*s1]
    for i in range(-2, 3):
        for j in range(-2, 3):
            for k in (-0.5, 0, 0.5):
                for kind in ("H", "T", "L"):
                    yield kind, [0, 0, i*0.55, k, 1, 0, j*0.55, -k]
    # Endpoint states of independently integrated, known-feasible
    # two-arc and CLC constructions with unequal lengths and both signs.
    for lengths, curvatures in [
        ((0.8, 1.6), (0.3, -0.6, 0.5)),
        ((1.7, 0.6), (-0.2, 0.5, -0.7)),
        ((0.9, 1.4), (0.4, 0.1, 0.8)),
        ((2., 0.7), (0.4, -0.2, 0.)),
        ((0.6, 1.2), (0., 0.5, -0.3)),
        ((1.4, 0.8), (0.2, 0.7, -0.4)),
        ((0.8, 1.3), (-0.5, -0.1, -0.7)),
        ((1.5, 0.9), (0.6, -0.5, 0.65)),
    ]:
        start = (1., -2., 0.3, curvatures[0])
        yield "T", list(start + path_end(start,lengths,curvatures))
    for lengths, (k0, k1) in [
        ((0.8, 2., 1.2), (0.5, 0.35)),
        ((1.3, 0.7, 0.6), (-0.5, -0.4)),
        ((1., 1.5, 0.8), (0.65, -0.6)),
        ((1.5, 2., 1.3), (-0.45, 0.55)),
        ((0.3, 0.7, 1.2), (0.2, 0.5)),
        ((1.1, 0.3, 0.5), (0.8, -1.)),
        ((0.4, 1.8, 0.6), (-0.2, -0.25)),
        ((0.9, 1.4, 1.7), (-0.6, 0.7)),
    ]:
        start = (-1., 2., -0.2, k0)
        yield "L", list(start + path_end(start,lengths,(k0,0.,0.,k1)))
    # Known feasible asymmetric fixed lengths, independently integrated.
    for lengths, curvatures in [
        ((0.8,1.5,1.2),(0.3,-0.5,0.2,0.6)),
        ((1.4,0.7,0.6),(-0.4,0.5,-0.4,0.2)),
        ((0.3,2.1,0.7),(0.,0.6,0.3,0.)),
        ((1.3,0.2,1.5),(0.8,0.3,-0.2,-0.5)),
        ((0.25,1.8,0.5),(-0.6,-0.4,0.5,0.1)),
        ((0.9,1.1,1.6),(0.2,0.4,0.7,0.8)),
        ((1.1,0.25,0.8),(-0.25,-0.3,-0.4,-0.5)),
        ((1.5,1.5,0.6),(0.4,0.,0.,-0.3)),
    ]:
        start=(1.,-2.,0.25,curvatures[0])
        yield "R", list(start + path_end(start,lengths,curvatures)) + [lengths[0],lengths[-1]]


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
        raise RuntimeError(f"Only {len(outputs)} of {len(rows)} results returned")
    schemas = {
        "F": ("upstream_fresnel.csv", ["a", "b", "c"], [
            "cos0", "sin0", "cos1", "sin1", "cos2", "sin2", "scalar_cos", "scalar_sin"]),
        "G": ("upstream_g1.csv", ["x0", "y0", "theta0", "x1", "y1", "theta1"],
              ["length", "kappa", "dkappa", "end_x", "end_y", "end_theta"]),
        "H": ("upstream_g2.csv", ["x0", "y0", "theta0", "k0", "x1", "y1", "theta1", "k1"],
              ["length", "end_x", "end_y", "end_theta", "end_kappa",
               "join_pos_error", "join_heading_error", "join_curvature_error",
               "length0", "lengthM", "length1", "join_k0", "join_k1"]),
    }
    for kind,name,extras in [
        ("D","upstream_g2_angle_limits.csv",["max_turn","max_divergence"]),
        ("R","upstream_g2_fixed_lengths.csv",["first_length","last_length"]),
    ]:
        schemas[kind]=(name,schemas["H"][1]+extras,schemas["H"][2])
    for kind, name in [("T", "upstream_g2_two_arc.csv"), ("L", "upstream_g2_clc.csv")]:
        schemas[kind] = (name, ["x0", "y0", "theta0", "k0", "x1", "y1", "theta1", "k1"],
                         ["length0", "lengthM", "length1", "join_k0", "join_k1",
                          "join_pos_error", "join_heading_error", "join_curvature_error"])
    for kind, (name, inputs, cols) in schemas.items():
        count, failed = 0, 0
        with (DATA / name).open("w", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(inputs + ["status"] + cols)
            for i, (typ, row) in enumerate(rows):
                if typ != kind:
                    continue
                out = outputs[i]
                if out[0] == "ok" and not all(math.isfinite(float(x)) for x in out[1:]):
                    out = ["error"]
                if out[0] != "ok":
                    failed += 1
                    out = ["error"] + [""] * len(cols)
                writer.writerow(row + out)
                count += 1
        print(f"{name}: {count} cases, {failed} upstream failures")


if __name__ == "__main__":
    main(sys.argv[1])
