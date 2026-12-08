#!/usr/bin/env python3
"""Freeze differential geometry and G1 heading derivatives from upstream."""
import csv
import subprocess
import sys
from pathlib import Path

DATA=Path(__file__).resolve().parents[2]/"tests/data"


def main(runner):
    rows=[]
    for k,dk,l in [(0,0,2),(0.5,0,3),(-0.8,0.4,4),(0.2,-0.5,2),(0,1,2),(-1.2,-0.15,3)]:
        for fraction in (0,0.35,0.8,1):
            for d in (-0.3,1.0):
                rows.append(("E",[0.3,-0.2,0.4,k,dk,l,l*fraction,d]))
    for a in (-1.2,-0.4,0.0,0.6,1.3):
        for b in (-0.9,0.0,0.8,1.4):
            rows.append(("Y",[0.2,-0.3,a,2.4,0.8,b]))
    rows.append(("Y",[0,0,0,2,0,0]))
    req="".join(f"{i} {t} "+" ".join(map(str,r))+"\n" for i,(t,r) in enumerate(rows))
    result=subprocess.run([runner],input=req,text=True,capture_output=True,check=True,timeout=120)
    outputs={}
    for line in result.stdout.splitlines():
        if line.startswith("RESULT,"):
            _,i,status,*values=line.split(",")
            if status!="ok":raise RuntimeError(line)
            outputs[int(i)]=values
    schemas={
        "E":("upstream_differential.csv",["x0","y0","theta0","k","dk","length","s","d"],
             [f"{tag}_{axis}" for tag in ("D","DD","DDD","DDDD","ISO_D","ISO_DD","ISO_DDD") for axis in ("x","y")]
             +["theta_min","theta_max","k_min","k_max","theta_tv","k_tv","curvature2","jerk2","snap2"]),
        "Y":("upstream_g1_derivatives.csv",["x0","y0","theta0","x1","y1","theta1"],
             [f"{p}_{d}" for p in ("L","k0","dk","A","B") for d in ("L","R","LL","LR","RR")]),
    }
    for typ,(name,inputs,cols) in schemas.items():
        count=0
        with (DATA/name).open("w",newline="") as f:
            w=csv.writer(f,lineterminator="\n")
            w.writerow(inputs+cols)
            for i,(t,row) in enumerate(rows):
                if t==typ:
                    w.writerow([*row,*outputs[i]])
                    count+=1
        print(f"Generated {count} {name} cases")


if __name__=="__main__":
    main(sys.argv[1])
