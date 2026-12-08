#!/usr/bin/env python3
"""Freeze two/three-point Dubins and PolyLine results from pinned upstream."""
import csv
import math
import subprocess
import sys
from pathlib import Path

DATA = Path(__file__).resolve().parents[2] / "tests/data"


def main(runner):
    rows = []
    for d in (0.15, 0.75, 1.8, 3.5, 7.0):
        for a in (-2.4, -0.8, 0.25, 1.6):
            for b in (-2.1, -0.3, 0.9, 2.6):
                rows.append(("U", [0.2, -0.3, a, d+0.2, -0.3, b, 1.0]))
    rows += [("U", [0.3, -0.4, a, 3.2, 1.7, b, k])
             for a,b,k in [(0.5,-0.7,0.2),(2.1,-2.3,0.7),(-1.2,1.4,2.0)]]
    triples = [
        [0,0,0,2,0,5,0,0,1],
        [0,0,0.4,1,1,3,0.5,-0.7,1],
        [0,0,2.1,0.3,0.7,1.1,0.2,-2.2,0.8],
        [0.2,0.1,-0.4,-1,2,2,3,1.2,1.3],
        [0,0,0,2,1,4,0,0.3,0.8],
        [0,0,-1.1,0.5,1.2,2.5,3.2,2.1,1.5],
        [0,0,0.1,0.2,-0.4,1.3,0.8,-1.0,1.0],
        [0,0,0,math.sin(0.73),1-math.cos(0.73),math.sin(2.02),1-math.cos(2.02),2.02,1],
    ]
    for mode in (0,1):
        rows.extend(("V",[mode,*case]) for case in triples)
    polylines = [
        [(0,0),(2,0),(2,1),(4,1)],
        [(-2,1),(-1,2),(0.6,0.2),(1,-0.3),(3,0.2)],
        [(0,0),(1.3,0.5),(1.7,2),(0,1.4)],
    ]
    for points in polylines:
        length=sum(math.dist(a,b) for a,b in zip(points,points[1:]))
        for x,y in [(-1,0.2),(1.4,-0.5),(3.7,1.1)]:
            rows.append(("W",[len(points),x,y,0.37*length,*[v for p in points for v in p]]))
    request = "".join(f"{i} {kind} "+" ".join(map(str,row))+"\n"
                      for i,(kind,row) in enumerate(rows))
    r=subprocess.run([runner],input=request,text=True,capture_output=True,check=True,timeout=120)
    outputs={}
    for line in r.stdout.splitlines():
        if line.startswith("RESULT,"):
            _,i,status,*data=line.split(",")
            if status!="ok":
                raise RuntimeError(f"Upstream failure: {line}")
            outputs[int(i)]=data
    schemas={
        "U": ("upstream_dubins.csv",["x0","y0","theta0","x1","y1","theta1","kmax"],
              ["type","length","l0","l1","l2","grad0","grad1"]),
        "V": ("upstream_dubins3p.csv",["method","x0","y0","theta0","xm","ym","x1","y1","theta1","kmax"],
              ["type0","type1","length","middle_heading","middle_s"]),
        "W": ("upstream_polyline.csv",["points","qx","qy","s"],
              ["length","xmin","ymin","xmax","ymax","projection_s","px","py","distance","ex","ey"]),
    }
    for kind,(name,inputs,cols) in schemas.items():
        count=0
        with (DATA/name).open("w",newline="") as f:
            writer=csv.writer(f,lineterminator="\n")
            writer.writerow(inputs+cols)
            for i,(typ,row) in enumerate(rows):
                if typ!=kind: continue
                if typ=="W":
                    row=[";".join(f"{x}:{y}" for x,y in zip(row[4::2],row[5::2])),*row[1:4]]
                writer.writerow([*row,*outputs[i]])
                count+=1
        print(f"Generated {count} cases in {name}")


if __name__ == "__main__":
    main(sys.argv[1])
