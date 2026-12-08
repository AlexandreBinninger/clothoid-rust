# Composite curves and G² splines

This chapter describes the native Rust port of the composite clothoid
and spline capabilities of [Clothoids](https://github.com/ebertolazzi/Clothoids)
by **Enrico Bertolazzi and Marco Frego**. The global single-arc spline
formulation is based on their 2018 research on curvature-continuous
clothoid interpolation. Their original work is the mathematical
foundation; the Rust code adapts the numerical solution to native
Rust data structures without external numerical dependencies.

## Composite curves

`CompositeCurve` stores an immutable list of positive-length clothoid
segments, validates their joins, and indexes the segments with cumulative
arc lengths. Straight lines and circular arcs are special cases of a
clothoid, so they participate in the same list.

```rust
use clothoid::{Clothoid, CompositeCurve, Continuity, Pose};

let a = Clothoid::segment(Pose::new(0., 0., 0.), 2.).unwrap();
let b = Clothoid::segment(a.end().unwrap().pose, 3.).unwrap();
let list = CompositeCurve::new([a, b], Continuity::G2).unwrap();

assert_eq!(list.length(), 5.);
let state = list.sample(3.).unwrap();
```

Continuity can be $G^0$ (position), $G^1$ (position and tangent)
or $G^2$ (position, tangent and curvature). Joins are checked modulo
$2\pi$ for heading. Positions are checked relative to the larger
adjacent arc length, curvatures relative to the smaller length,
and headings in radians, against a tolerance of $10^{-10}$. The list rejects empty,
zero-length, disconnected and numerically unrepresentable segments.

Global parameter lookup uses binary search and runs in
$\mathcal{O}(\log n)$ time.
At an exact join, the preceding segment's endpoint is returned.
The list offers reversal and a separate closure check. A fixed-size
G² Hermite path can be converted with `CompositeCurve::from_g2`.

The shared `ArcLengthCurve` trait provides generic evaluation for
`Clothoid`, `G2Curve`, `CompositeCurve`, and `ClothoidSpline`.

## Interpolating many points

![A natural clothoid spline through six waypoints and its piecewise-linear, continuous signed curvature profile](assets/spline-curvature.svg)

*The waypoint markers correspond to the knots in the curvature plot.
Curvature stays continuous even though its slope can change at a knot.*

```rust
use clothoid::{ClothoidSpline, Point};

let points = [
    Point::new(0., 0.),
    Point::new(1., 0.5),
    Point::new(2.5, 1.2),
    Point::new(4., 0.3),
    Point::new(5., 0.6),
];

let spline = ClothoidSpline::interpolate(&points).unwrap();
let state = spline.sample(spline.length() / 2.).unwrap();
```

The following endpoint conditions are supported:

| API | Boundary condition |
| --- | --- |
| `interpolate` | Open, zero endpoint curvature (natural) |
| `interpolate_clamped` | Open, specified initial and final headings (P1-type) |
| `interpolate_periodic` | Closed, matching position, tangent and curvature (P2-type) |
| `from_samples` | Prescribed position, tangent and curvature at every waypoint |

The periodic input can omit or repeat the first point at the end.
The returned `waypoint_parameters()` contains one arc length per
waypoint; periodic splines include the closing duplicate.

## Global single-clothoid-per-interval formulation

Following the spline formulation of Bertolazzi and Frego, consider
waypoints $\mathbf{P}_0,\ldots,\mathbf{P}_n$ and one unknown tangent
heading $\theta_i$ at each knot. Each interval is fit with the $G^1$
Hermite solver, producing length $L_i$ and endpoint curvatures
$\kappa_i^{\mathrm{start}}$ and $\kappa_i^{\mathrm{end}}$.

One clothoid per interval means the unknown angles must satisfy the
interior continuity equations

$$
\boxed{\kappa_{i-1}^{\mathrm{end}}-\kappa_i^{\mathrm{start}}=0},
\qquad i=1,\ldots,n-1.
$$

The two remaining degrees of freedom are constrained by the
boundary conditions:

| Condition | Equations |
| --- | --- |
| Natural | $\kappa_0^{\mathrm{start}}=\kappa_{n-1}^{\mathrm{end}}=0$ |
| Clamped (P1-type) | $\theta_0=\theta_{\mathrm{start}},\quad\theta_n=\theta_{\mathrm{end}}$ |
| Periodic (P2-type) | $\theta_0=\theta_n\pmod{2\pi},\quad\kappa_{n-1}^{\mathrm{end}}=\kappa_0^{\mathrm{start}}$ |

### Differentiate the G¹ solver rather than approximate it

For one interval the chord-frame phase is

$$
\varphi(t)=(1-t)\phi_0+t\phi_1+A(t^2-t).
$$

Write $M_k$ for its generalized Fresnel moments and
$g=\operatorname{Im}(M_0)$. Implicit differentiation at $g=0$ yields

$$
\begin{aligned}
g_A &= \operatorname{Re}(M_2-M_1),\\
\frac{\mathrm{d}A}{\mathrm{d}\phi_0} &=
-\frac{\operatorname{Re}(M_0-M_1)}{g_A},\\
\frac{\mathrm{d}A}{\mathrm{d}\phi_1} &=
-\frac{\operatorname{Re}(M_1)}{g_A}.
\end{aligned}
$$

With $H=\operatorname{Re}(M_0)$ and $\delta=\phi_1-\phi_0$, the
dimensionless endpoint curvatures (physical curvature multiplied by
chord length $D$) are

$$
K_{\mathrm{start}}=(\delta-A)H,\qquad
K_{\mathrm{end}}=(\delta+A)H.
$$

Their derivatives follow by differentiating $H$ with the same
Fresnel moments. Each continuity residual depends only on the
three neighboring knot angles, so the open-spline Jacobian is
tridiagonal:

$$
J=
\begin{pmatrix}
\ast & \ast & 0 & 0 & 0\\
\ast & \ast & \ast & 0 & 0\\
0 & \ast & \ast & \ast & 0\\
0 & 0 & \ast & \ast & \ast\\
0 & 0 & 0 & \ast & \ast
\end{pmatrix}.
$$

The periodic system has two additional corner entries, linking
the first and last unknowns. The Rust port uses Thomas elimination
for the open system and a rank-two Woodbury correction for the
cyclic system. Each Newton iteration requires $\mathcal{O}(n)$
work and storage, with backtracking to reduce residuals.

To improve behavior with uneven waypoint spacing, interior curvature
jumps are normalized by the smaller neighboring chord length.
Initial angles come from length-weighted adjacent chord directions;
natural boundary estimates follow the small-angle zero-curvature
condition. For typical smooth data, the global solve produces exactly
one arc per interval. Final dimensional curves and joins are validated.

## Hermite fallback and limitations

If the single-arc nonlinear system does not converge, the port uses
a more flexible three-clothoid G² connection per interval with
locally estimated knot headings and curvatures. This preserves the
boundary conditions and waypoint interpolation when the fallback
succeeds. Inspect `method()` to distinguish `SingleClothoid`
from `Hermite`. Explicit waypoint states passed to `from_samples`
always use the Hermite method.

The port does not yet implement all of the variational targets
(e.g. length, bending energy or curvature-rate energy) from the
original paper. The nonlinear system and fallback are bounded,
and difficult, degenerate or extremely scaled data can return an
error. Neither method guarantees a globally optimal spline or
absence of self-intersections.

The clamped and periodic cases have been compared with the original
P1/P2 solvers; see [upstream-comparison.md](upstream-comparison.md).

## Please cite the original authors

If you use these spline algorithms, please cite **Enrico Bertolazzi and
Marco Frego**, especially [Interpolating clothoid splines with curvature
continuity (2018)](https://doi.org/10.1002/mma.4700),
[G¹ fitting with clothoids (2015)](https://doi.org/10.1002/mma.3114)
and [On the G² Hermite interpolation problem with clothoids
(2018)](https://doi.org/10.1016/j.cam.2018.03.029).
See the [full acknowledgements and references](credits.md) and
[extensible BibTeX bibliography](../CITATION.bib).
