#!/usr/bin/env python3
"""Frozen endpoint-state, smoothing and restricted-list queries."""
import csv
import subprocess
import sys
from pathlib import Path

DATA = Path(__file__).resolve().parents[2] / "tests/data"


def cases():
    point_sets = [
        [(0, 0), (1, 0.5), (2.5, 1.2), (4, 0.3), (5, 0.6)],
        [(0, 0), (0.4, 0.15), (1.8, 0.8), (2.4, 0.5), (4, -0.2), (5, 0.3)],
        [(0, 0), (2, 0.2), (3.5, 0.1), (4, 0.4)],
        [(0, 0), (1, 0), (3, 0), (4, 0)],
    ]
    for points in point_sets:
        yield 0, points, [0.2, 0.1, -0.1, -0.2]
        yield 1, points, []
        yield 3, points, [1.4, 1.2, 0, 1]
        yield 3, points, [2.8, -0.3, 1, len(points)-2]
        yield 2, points, [0.5, 0.8, 0.1, 0.3]
    line = [(0, 0), (1, 0), (2, 0), (3, 0), (4, 0)]
    # The upstream multi-interval query includes the full last segment
    # in one traversal branch; the last row exposes the out-of-range result.
    yield 2, line, [2.1, 0.5, 0.2, 2.3]
    yield 2, line, [3.9, 0.5, 0.2, 2.3]


def main(runner):
    rows = list(cases())
    requests = [" ".join(map(str, [i, "Z", mode, len(points)] +
                             [v for p in points for v in p] + args))
                for i, (mode, points, args) in enumerate(rows)]
    result = subprocess.run([runner], input="\n".join(requests)+"\n",
                            capture_output=True, text=True, check=True, timeout=120)
    outputs = {}
    for line in result.stdout.splitlines():
        if line.startswith("RESULT,"):
            _, index, *values = line.split(",")
            outputs[int(index)] = values
    assert len(outputs) == len(rows)
    with (DATA / "upstream_list_completion.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["mode", "points", "arguments", "status", "output"])
        for i, (mode, points, args) in enumerate(rows):
            status, *values = outputs[i]
            writer.writerow([mode, ";".join(f"{x}:{y}" for x, y in points),
                             ";".join(map(str, args)), status, ";".join(values)])
    print(f"Generated {len(rows)} list comparisons")


if __name__ == "__main__":
    main(sys.argv[1])
