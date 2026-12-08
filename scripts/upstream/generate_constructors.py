#!/usr/bin/env python3
"""Freeze primitive constructors, G1 lists and independent forward endpoints."""
import csv
import math
import subprocess
import sys
from pathlib import Path

DATA = Path(__file__).resolve().parents[2] / "tests/data"


def main(runner):
    rows = []
    for d in (0.25, 1.0, 3.5):
        for theta in (-2.5, -1.2, -0.3, 0.0, 0.3, 1.2, 2.5):
            rows.append(("A", [0.2, -0.3, theta, 0.2+d, -0.3]))
    for sign in (-1, 1):
        for turn in (0.15, 0.8, 1.7, 3.0, 4.7, 5.8):
            p = lambda t: (math.sin(t)/0.7, sign*(1-math.cos(t))/0.7)
            rows.append(("C", [0, 0, *p(turn*0.35), *p(turn)]))
    rows.append(("C", [0, 0, 1, 0, 3, 0]))
    for a in (0.3, 1, 3):
        for b in (0.2, 1.1, 4):
            for turn in (-1.8, -0.5, 0.0, 0.7, 1.6):
                rows.append(("K", [0, 0, a, 0, a+b*math.cos(turn), b*math.sin(turn)]))
    for theta in (-0.8, 0.0, 0.9):
        for k,dk,l in [(0,0,2),(0.5,0,2),(-0.3,0.2,2.5),(0.2,-0.35,1.8),
                       (0,0.4,2.1),(-0.7,0.25,1.5),(0.12,0.18,3.0)]:
            rows.append(("M",[0.3,-0.2,theta,k,dk,l]))
    lists=[
        [(0,0),(1,0.3),(2,1.1),(3,0.2)],
        [(0,0),(1,0),(2,0)],
        [(0,0),(0.2,0.4),(1.5,0.5),(2,1.2),(3,2.1)],
        [(math.cos(2*math.pi*i/8),math.sin(2*math.pi*i/8)) for i in range(8)],
    ]
    lists[-1].append(lists[-1][0])
    for points in lists:
        rows.append(("J",[0,len(points),*(v for p in points for v in p)]))
    poses=[(0,0,0.3),(1,1,0.6),(2,1,-0.4),(3,0.5,-0.3)]
    rows.append(("J",[1,len(poses),*(v for p in poses for v in p)]))
    request="".join(f"{i} {kind} "+" ".join(map(str,row))+"\n"
                    for i,(kind,row) in enumerate(rows))
    result=subprocess.run([runner],input=request,text=True,capture_output=True,check=True,timeout=120)
    outputs={}
    for line in result.stdout.splitlines():
        if line.startswith("RESULT,"):
            _,i,status,*values=line.split(",")
            outputs[int(i)]=(status,values)
    schemas={
        "A":("upstream_circle_g1.csv",["x0","y0","theta0","x1","y1"],["length","kappa","start_heading","end_heading"]),
        "C":("upstream_circle_three_points.csv",["x0","y0","xm","ym","x1","y1"],["length","kappa","start_heading","end_heading"]),
        "K":("upstream_biarc_three_points.csv",["x0","y0","xm","ym","x1","y1"],["length","l0","l1","k0","k1","start_heading","middle_heading","end_heading"]),
        "M":("upstream_forward.csv",["x0","y0","theta0","k0","source_dk","source_length"],["x1","y1","forward_ok","forward_length","forward_k0","forward_dk"]),
        "J":("upstream_g1_lists.csv",["mode","points"],["length","segment_data"]),
    }
    for kind,(name,inputs,cols) in schemas.items():
        count=0
        with (DATA/name).open("w",newline="") as file:
            writer=csv.writer(file,lineterminator="\n")
            writer.writerow(inputs+["status"]+cols)
            for i,(typ,row) in enumerate(rows):
                if typ!=kind: continue
                status,values=outputs[i]
                if kind=="J":
                    stride=2+row[0]
                    row=[row[0],";".join(":".join(map(str,row[j:j+stride])) for j in range(2,len(row),stride))]
                    if status=="ok": values=[values[0],";".join(values[1:])]
                writer.writerow([*row,status,*values])
                count+=1
        print(f"Generated {count} cases in {name}")


if __name__=="__main__":
    main(sys.argv[1])
