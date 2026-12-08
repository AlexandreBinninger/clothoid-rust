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

The continuity level may be G0 (position), G1 (position and tangent)
or G2 (position, tangent and curvature). Joins are checked modulo 2π
for heading. Positions are checked relative to the larger adjacent
arc length, curvatures relative to the smaller length, and headings
in radians, against a tolerance of 1e-10. The list rejects empty,
zero-length, disconnected and numerically unrepresentable segments.

Global parameter lookup uses binary search and runs in O(log n).
At an exact join, the preceding segment's endpoint is returned.
The list offers reversal and a separate closure check. A fixed-size
G² Hermite path can be converted with `CompositeCurve::from_g2`.

The shared `ArcLengthCurve` trait provides generic evaluation for
`Clothoid`, `G2Curve`, `CompositeCurve`, and `ClothoidSpline`.

## Interpolating many points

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

Following the spline formulation of Bertolazzi and Frego, define
one unknown tangent heading θᵢ at each knot. Each interval is fit
with the G¹ Hermite solver, producing its length and its two endpoint
curvatures. Match the outgoing and incoming curvature at each interior
knot. For an open spline, impose either the two prescribed tangent
angles or zero endpoint curvature. For a periodic spline, match
curvature at the closing knot and identify its tangent with the
initial tangent modulo 2π.

The G¹ lateral-displacement equation in the chord frame has phase

    φ(t) = (1-t)*φ0 + t*φ1 + A*(t²-t).

Write M_k for the generalized Fresnel moments and g = Im(M_0).
Implicit differentiation at g=0 yields:

    g_A = Re(M_2 - M_1)
    dA/dφ0 = -Re(M_0 - M_1)/g_A
    dA/dφ1 = -Re(M_1)/g_A

With H = Re(M_0) and δ = φ1 - φ0, the dimensionless endpoint
curvatures (curvature multiplied by chord length) are

    K_start = (δ - A)*H
    K_end   = (δ + A)*H.

Their derivatives follow by differentiating H using the same
Fresnel moments. Each continuity residual depends on at most the
three neighboring knot angles. Consequently the Newton Jacobian is
tridiagonal for an open spline and cyclic tridiagonal for a periodic
spline. A chord-length-scaled residual improves behavior when waypoint
spacing varies. The Rust port uses Thomas elimination for the open
system and a rank-two Woodbury correction for the cyclic system.
Each Newton iteration has O(n) work and memory, with backtracking
for residual reduction.

The initial angles are estimated from adjacent chord directions,
weighted by their lengths. The natural boundary estimate follows
the small-angle zero-curvature condition. For typical smooth data
the global solve produces just one arc per interval; the final
dimensional curve and all joins are validated.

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
