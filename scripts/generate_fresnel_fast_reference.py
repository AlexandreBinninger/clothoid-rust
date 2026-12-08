#!/usr/bin/env python3
"""100-digit independent reference for the fast canonical primitive path."""
import csv
import math
import random
from pathlib import Path
import mpmath as mp

mp.mp.dps = 100
OUT = Path(__file__).resolve().parents[1] / "tests/data/fresnel_fast.csv"


def cases():
    # Each primitive interval boundary, origin, and asymptotic crossover.
    for u in [i * 0.5 for i in range(15)]:
        for delta in [-1e-10, 0., 1e-10]:
            for q in [0.5, 2., 12., 100., 1e8]:
                for sign in [-1, 1]:
                    yield sign * 2 * q, sign * 2 * math.sqrt(q) * (u + delta), 0.37
    # Guard boundaries and near-cancellation in moderate phases.
    for q in [0.499999999, 0.5, 0.500000001, 1., 4., 16., 64.]:
        for delta in [-1e-8, 0., 1e-8]:
            for b in [4*q+2+delta, -(4*q+2+delta), 128-2*q+delta, -128+delta]:
                yield 2*q, b, -0.71
    rng = random.Random(73574)
    for _ in range(400):
        q = rng.choice([-1, 1]) * 10 ** rng.uniform(-0.4, 2.0)
        yield 2*q, rng.uniform(-5, 5) * q, rng.uniform(-math.pi, math.pi)


def reference(a,b,c):
    q,b,c=mp.mpf(a)/2,mp.mpf(b),mp.mpf(c)
    scale=mp.sqrt(2*abs(q)/mp.pi)
    z=scale*b/(2*q)
    sign=mp.sign(q)
    f=lambda t:mp.fresnelc(t)+1j*sign*mp.fresnels(t)
    i0=mp.exp(1j*(c-b*b/(4*q)))*(f(z+scale)-f(z))/scale
    e0,e1=mp.exp(1j*c),mp.exp(1j*(q+b+c))
    i1=((e1-e0)/1j-b*i0)/(2*q)
    i2=((e1-i0)/1j-b*i1)/(2*q)
    return i0,i1,i2


def main():
    with OUT.open("w",newline="") as f:
        writer=csv.writer(f,lineterminator="\n")
        writer.writerow(["a","b","c","cos0","sin0","cos1","sin1","cos2","sin2"])
        for a,b,c in cases():
            values=reference(a,b,c)
            writer.writerow([repr(a),repr(b),repr(c)]+
                            [mp.nstr(part,25) for v in values for part in [v.real,v.imag]])
    print(f"Wrote {OUT}")


if __name__=="__main__":
    main()
