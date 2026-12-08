#!/usr/bin/env python3
"""Generate independent 100-decimal-digit Fresnel references.

Optional development-only dependency: mpmath.
Run: python3 scripts/generate_fresnel_reference.py
Inputs are converted from the exact binary64 values exercised by Rust.
"""
import csv
import math
import random
from pathlib import Path

import mpmath as mp

mp.mp.dps = 100


def reference(a, b, c):
    q = mp.mpf(a) / 2
    b, c = mp.mpf(b), mp.mpf(c)
    rotation = mp.exp(1j*c)
    phase = lambda t: rotation * mp.exp(1j * (q*t*t + b*t))
    if abs(q) + abs(b) < 80:
        return [mp.quad(lambda t: t**k * phase(t), [0, 1]) for k in range(3)]

    e0, e1 = phase(0), phase(1)
    if q == 0:
        i0 = (e1 - e0) / (1j*b)
        i1 = (e1 - i0) / (1j*b)
        i2 = (e1 - 2*i1) / (1j*b)
    else:
        # Independent closed form using mpmath's classical Fresnel functions.
        scale = mp.sqrt(2*abs(q)/mp.pi)
        z0 = scale*b/(2*q)
        z1 = z0 + scale
        sign = mp.sign(q)
        f = lambda z: mp.fresnelc(z) + 1j*sign*mp.fresnels(z)
        i0 = rotation * mp.exp(-1j*b*b/(4*q)) * (f(z1)-f(z0))/scale
        i1 = ((e1-e0)/1j-b*i0)/(2*q)
        i2 = ((e1-i0)/1j-b*i1)/(2*q)
    return [i0, i1, i2]


def cases():
    yield from [
        (0, 0, 0), (0, 0, 1e100), (0, 1e-12, 0),
        (1e-300, -1e-300, 0), (0, 2*math.pi, 0),
        (0, 1e15, 0.3), (0, -128.0001, 0),
        (math.pi, 0, 0), (4*math.pi, 0, 0),
        (1e-12, 1e6, 0.7), (-1e-12, -1e15, -0.3),
        (2e15, -1e15, 1e100), (-2e15, 1e15, -1e100),
        (2e15, -999999999999999.9, 0.0),
        (2e15, 1e15, 0), (-2e15, -1e15, 0),
        (2e15, 0, 0), (2e15, -1e15 + 0.25, 0),
        (0.5, 1e15, 0), (1e-9, -1e15, 1e100),
    ]
    # Regime boundaries (including stationary points and both signs).
    for q in [0.000049999, 0.00005, 0.000050001, 0.249999,
              0.25, 0.250001, 0.999999, 1, 1.000001,
              31.99999, 32, 32.00001, 63.99999, 64, 64.00001,
              100, 1000, 1e6, 1e12, 1e15]:
        for fraction in [0, -1, -2, 1]:
            yield (2*q, fraction*q, 0.2)
            yield (-2*q, -fraction*q, -0.2)
    for q in [40, 100, 10000, 1e8, 1e14]:
        for factor in [13.999999, 14, 14.000001]:
            for b in [factor*math.sqrt(q), -factor*math.sqrt(q),
                      factor*math.sqrt(q)-2*q, -factor*math.sqrt(q)-2*q]:
                yield (2*q, b, -0.7)
    rng = random.Random(426)
    for _ in range(180):
        q = rng.choice([-1, 1]) * 10**rng.uniform(-10, 14)
        # Both stationary and nonstationary cases across many scales.
        b = rng.choice([rng.uniform(-3, 3)*q,
                        rng.choice([-1, 1])*10**rng.uniform(-10, 15)])
        yield (2*q, b, rng.uniform(-math.pi, math.pi))


def main():
    output = Path(__file__).resolve().parents[1] / "tests/data/fresnel.csv"
    with output.open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["a", "b", "c", "cos0", "sin0", "cos1", "sin1", "cos2", "sin2"])
        for a, b, c in cases():
            a, b, c = float(a), float(b), float(c)
            if abs(a) > 2e15 or abs(b) > 1e15:
                continue
            m = reference(a, b, c)
            writer.writerow([repr(a), repr(b), repr(c)] +
                            [mp.nstr(part, 25) for z in m for part in [z.real, z.imag]])
    print(f"Wrote {output}")


if __name__ == "__main__":
    main()
