# Clothoids in Python

Native Python bindings to **clothoid-rust**, an independent BSD-2-Clause Rust port of the original [Clothoids](https://github.com/ebertolazzi/Clothoids) C++ library by **Enrico Bertolazzi and Marco Frego**. The geometry and numerical algorithms are implemented in Rust, not Python. This is not an official distribution of the C++ project.

## Quick start

Python 3.10 or later (regular CPython builds). Install from [PyPI](https://pypi.org/project/clothoid-rust/):

```sh
pip install clothoid-rust
```

```python
from clothoid_rust import Curve

# Starting position (0, 0), heading 0 radians, initial curvature 0,
# curvature rate 0.1, and total length 5.
curve = Curve(0, 0, 0, 0, 0.1, 5)
mid = curve.sample(2.5)
print(mid.x, mid.y, mid.heading, mid.curvature)

# Fit a G1 clothoid to two (x, y, heading) poses.
fit = Curve.fit_g1((0, 0, 0), (5, 2, 0.5))
print(fit.length, fit.project(2, 1).distance)

# G2 spline through planar points with zero curvature at its ends.
spline = Curve.spline([(0, 0), (2, 1), (4, 0), (6, 1)])
print(spline.waypoint_parameters())
```

To plot a curve with NumPy and Matplotlib (optional, install separately):

```python
import numpy as np
import matplotlib.pyplot as plt

s = np.linspace(0, spline.length, 300)
x, y, heading, curvature = np.asarray(spline.sample_many(s)).T
fig, (ax, kax) = plt.subplots(2, 1)
ax.plot(x, y)
ax.set_aspect("equal")
kax.plot(s, curvature)
kax.set(xlabel="Arc length", ylabel="Curvature")
plt.show()
```

## API at a glance

| Operation | Meaning |
| --- | --- |
| `Curve(x, y, heading, k0, dk, length)` | Clothoid, circle (`dk=0`), or line (`k0=dk=0`) |
| `Curve.fit_g1(start, end)` | Match position and tangent, each a triple |
| `Curve.fit_g2(start, end)` | Match position, tangent and curvature, each a quadruple |
| `Curve.spline(points)` | Natural G2 spline through `(x, y)` pairs |
| `Curve.spline_clamped(points, h0, h1)` | Prescribe endpoint headings |
| `Curve.spline_periodic(points)` | Close a G2 spline |
| `curve.length`, `curve.sample(s)` | Total length and sample with named fields |
| `curve.sample_many(parameters)` | Rows `(x, y, heading, curvature)`; one native call, GIL released during computation |
| `curve.offset_position(s, d)` | Offset point at **base** arc length; positive distance is left |
| `curve.project(x, y)` | Closest point (`s`, `x`, `y`, `distance`, `lateral`) |
| `curve.bounds()` | Tight bounds (`min_x`, `min_y`, `max_x`, `max_y`) |
| `curve.segments()` | Six-column rows `(x, y, heading, k0, dk, length)` |
| `curve.waypoint_parameters()` | Base arc lengths at the spline's waypoints |
| `fresnel(a, b, c)` | Integral over [0, 1] of cosine and sine of `a*t²/2 + b*t + c` |

Headings are radians. Arc length is in `[0, curve.length]`. Use consistent length units. Solver and geometry failures raise `ValueError` or `RuntimeError`; a valid solution is not guaranteed for arbitrary endpoint data. This initial binding covers common operations, not the entire Rust API. Type hints are bundled; NumPy is not a required dependency.

[Interactive playground](https://alexandrebinninger.github.io/clothoid-rust/) · [Rust documentation](https://docs.rs/clothoid-rust) · [Numerical conventions](https://github.com/AlexandreBinninger/clothoid-rust/blob/main/docs/release.md)

## Scientific credit

Please cite **the original researchers and their papers** when using these algorithms in research, not this port:

- Bertolazzi & Frego, [G¹ fitting with clothoids](https://doi.org/10.1002/mma.3114).
- Bertolazzi & Frego, [On the G² Hermite interpolation problem with clothoids](https://doi.org/10.1016/j.cam.2018.03.029).
- Bertolazzi & Frego, [Interpolating clothoid splines with curvature continuity](https://doi.org/10.1002/mma.4700).
- Frego & Bertolazzi, [Point-Clothoid Distance and Projection Computation](https://doi.org/10.1137/18M1200439).

[Full acknowledgements and bibliography](https://github.com/AlexandreBinninger/clothoid-rust/blob/main/docs/credits.md). Both BSD-2-Clause license notices are included in the distribution.
