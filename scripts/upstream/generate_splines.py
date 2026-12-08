#!/usr/bin/env python3
"""Generate P1/P2 and P4–P9 spline comparisons using the pinned C++ adapter."""
import csv
import math
import subprocess
import sys
from pathlib import Path

DATA = Path(__file__).resolve().parents[2] / "tests/data"


def cases():
    yield "clamped", 0.0, 0.0, [(0, 0), (1, 0), (3, 0), (4, 0)]
    yield "clamped", 0.2, -0.3, [(0, 0), (0.4, 0.15), (1.8, 0.8), (2.4, 0.5), (4, -0.2), (5, 0.3)]
    for n in (5, 11, 36):
        x = [2.0*i/(n-1) for i in range(n)]
        yield "clamped", math.pi/4, math.atan(math.cos(2)), [(t, math.sin(t)) for t in x]
    for n in (4, 8, 12, 20):
        pts = [(2*math.cos(math.tau*i/n), 2*math.sin(math.tau*i/n)) for i in range(n)]
        yield "periodic", 0, 0, pts
    yield "periodic", 0, 0, [(0, 0), (2, 0), (3, 1), (2, 3), (0, 2), (-0.5, 0.8)]
    for n in (8, 16):
        pts = [(3*math.cos(math.tau*i/n), 2*math.sin(math.tau*i/n)) for i in range(n)]
        yield "periodic", 0, 0, pts


def variational_cases():
    point_sets = [
        [(0,0),(1,0),(3,0),(4,0)],
        [(0,0),(1,0.5),(2.5,1.2)],
        [(0,0),(1,0.5),(2.5,1.2),(4,0.3),(5,0.6)],
        [(0,0),(0.4,0.15),(1.8,0.8),(2.4,0.5),(4,-0.2),(5,0.3)],
        [(2*i/10,math.sin(2*i/10)) for i in range(11)],
        [(2*math.cos(i*0.4),2*math.sin(i*0.4)) for i in range(6)],
    ]
    for target in range(4,10):
        for points in point_sets:
            yield target, points


def generate_variational(runner):
    rows = list(variational_cases())
    requests = [" ".join([str(i),"N",str(target),str(len(points))]+
                         [str(v) for point in points for v in point])
                for i,(target,points) in enumerate(rows)]
    result=subprocess.run([runner],input="\n".join(requests)+"\n",text=True,
                          capture_output=True,check=True,timeout=120)
    outputs={}
    for line in result.stdout.splitlines():
        if line.startswith("RESULT,"):
            _,index,*values=line.split(",")
            outputs[int(index)]=values
    if len(outputs)!=len(rows):
        raise RuntimeError("Incomplete variational spline comparison output")
    failures=0
    with (DATA/"upstream_spline_variational.csv").open("w",newline="") as f:
        writer=csv.writer(f,lineterminator="\n")
        writer.writerow(["target","points","status","objective","length","headings"])
        for i,(target,points) in enumerate(rows):
            values=outputs[i]
            if values[0]=="ok" and all(math.isfinite(float(x)) for x in values[1:]):
                fields=["ok",values[1],values[2],";".join(values[3:])]
            else:
                fields=["error","","",""]
                failures+=1
            writer.writerow([target,";".join(f"{x}:{y}" for x,y in points)]+fields)
    print(f"Generated {len(rows)} P4–P9 spline comparisons, {failures} upstream failures")


def main(runner):
    rows = list(cases())
    requests = []
    for i, (mode, start, end, points) in enumerate(rows):
        xy = points + [points[0]] if mode == "periodic" else points
        parts = [str(i), "S" if mode == "clamped" else "P", str(len(xy))]
        if mode == "clamped":
            parts += [str(start), str(end)]
        parts += [str(v) for point in xy for v in point]
        requests.append(" ".join(parts))
    result = subprocess.run([runner], input="\n".join(requests)+"\n", text=True,
                            capture_output=True, check=True, timeout=120)
    outputs = {}
    for line in result.stdout.splitlines():
        if line.startswith("RESULT,"):
            _, index, *values = line.split(",")
            outputs[int(index)] = values
    if len(outputs) != len(rows):
        raise RuntimeError("Incomplete spline comparison output")
    with (DATA / "upstream_spline.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["mode", "start_heading", "end_heading", "points", "status", "length", "headings"])
        for i, (mode, start, end, points) in enumerate(rows):
            values = outputs[i]
            if values[0] == "ok" and all(math.isfinite(float(x)) for x in values[1:]):
                fields = ["ok", values[1], ";".join(values[2:])]
            else:
                fields = ["error", "", ""]
            writer.writerow([mode, start, end, ";".join(f"{x}:{y}" for x,y in points)] + fields)
    print(f"Generated {len(rows)} P1/P2 spline comparisons")
    generate_variational(runner)


if __name__ == "__main__":
    main(sys.argv[1])
