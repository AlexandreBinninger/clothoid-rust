#!/usr/bin/env python3
"""Reference data for upstream range angles, ellipse candidates and profiles."""

import csv
import math
import subprocess
import sys
from pathlib import Path

DATA = Path(__file__).resolve().parents[2] / "tests/data"


def cases():
    for mode in (0, 1):
        for d in (0.15, 0.75, 1.8, 3.5, 7.0):
            for th in (-2.4, -0.8, 0.25, 1.6):
                yield "a", [mode, 0.2, -0.3, d+0.2, -0.3, th, 1.]
        for th, k in [(0.5, 0.2), (2.1, 0.7), (-1.2, 2.0)]:
            yield "a", [mode, 0.3, -0.4, 3.2, 1.7, th, k]
    for triple in [
        [0, 0, 0, 2, 0, 5, 0, 0, 1],
        [0, 0, 0.4, 1, 1, 3, 0.5, -0.7, 1],
        [0, 0, 2.1, 0.3, 0.7, 1.1, 0.2, -2.2, 0.8],
        [0.2, 0.1, -0.4, -1, 2, 2, 3, 1.2, 1.3],
        [0, 0, 0, 2, 1, 4, 0, 0.3, 0.8],
        [0, 0, -1.1, 0.5, 1.2, 2.5, 3.2, 2.1, 1.5],
        [0, 0, 0.1, 0.2, -0.4, 1.3, 0.8, -1.0, 1.0],
        [0, 0, 0, math.sin(0.73), 1-math.cos(0.73),
         math.sin(2.02), 1-math.cos(2.02), 2.02, 1],
    ]:
        yield "V", [2, *triple]
    for s, k in [
        ([0, 1, 3, 4], [0, 0, 0, 0]),
        ([0, 1.2, 2.5, 5], [-0.2, 0.4, -0.1, 0.2]),
        ([3, 4, 4.2, 6.3, 8.5], [0.1, 0.3, 0.5, -0.4, -0.2]),
        ([0, 0.5, 1, 2], [1, 1, 1, 1]),
        ([-2, -1, 0, 1, 5, 7], [0.9, 0.5, -0.8, 0.1, -0.1, 0.3]),
    ]:
        yield "p", [len(s), 0.3, -0.4, 0.5, *[x for pair in zip(s, k) for x in pair]]


def main(runner):
    rows = list(cases())
    request = "".join(f"{i} {mode} "+" ".join(map(str, args))+"\n"
                      for i, (mode, args) in enumerate(rows))
    result = subprocess.run([runner], input=request, text=True, capture_output=True,
                            check=True, timeout=120)
    outputs = {}
    for line in result.stdout.splitlines():
        if line.startswith("RESULT,"):
            _, i, status, *values = line.split(",")
            outputs[int(i)] = [status, ";".join(values)]
    assert len(outputs) == len(rows)
    with (DATA / "upstream_final_parity.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["mode", "arguments", "status", "output"])
        for i, (mode, args) in enumerate(rows):
            writer.writerow([mode, ";".join(map(str, args)), *outputs[i]])
    print(f"Generated {len(rows)} final-parity cases")


if __name__ == "__main__":
    main(sys.argv[1])
