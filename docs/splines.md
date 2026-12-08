# Composite curves and G² splines

This chapter describes the native Rust port of the composite clothoid
and spline capabilities of [Clothoids](https://github.com/ebertolazzi/Clothoids)
by **Enrico Bertolazzi and Marco Frego**. The global single-arc spline
formulation is based on their 2018 research on curvature-continuous
clothoid interpolation. Their original work is the mathematical
foundation; the Rust code adapts the numerical solution to native
Rust data structures without external numerical dependencies.

## Composite curves

`CompositeCurve` stores a validated list of positive-length clothoid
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

## Curvature profiles and incremental lists

The upstream list builder can also integrate a piecewise-linear
curvature law rather than fit spatial waypoints. Given ordered
arc-length knots $s_i$ with signed curvatures $\kappa_i$, the
interval parameters are

$$
L_i=s_{i+1}-s_i,\qquad \kappa'_i=\frac{\kappa_{i+1}-\kappa_i}{L_i}.
$$

The first pose initializes integration; each segment starts at the
actual preceding endpoint. The abscissae are rebased to zero.

```rust
use clothoid::{CompositeCurve, Pose};

let mut list = CompositeCurve::from_curvature_profile(
    Pose::default(),
    &[0., 1., 3., 4.],
    &[0., 0.2, -0.1, 0.],
).unwrap();

list.push_clothoid(0., 0., 2.).unwrap();
let nodes = list.nodes().unwrap();
```

`nodes` returns global arc lengths with positions, headings and
curvatures (upstream STK/XY), taking the following segment's state at
an interior join. Ordinary `sample` instead takes the preceding state
at an exact join. This distinction matters for G⁰/G¹ lists.

`push_segment`, `push_clothoid` and `push_g1` validate the current
continuity requirement before changing the list. The next geometric
query builds a fresh AABB hierarchy, while existing clones retain
their old geometry and cached index.

### Text interoperability

`export_table` writes the upstream six-column tab-separated format
(`x y theta0 kappa0 dkappa L`); `from_table` reads it and validates
continuity. Decimal values round-trip the stored f64 parameters.
The upstream `save`/load endpoint record format (two rows of
`x y theta kappa` per arc, separated by comments) is supported by
`save_endpoints` and `from_endpoint_table`. The latter refits G¹
arcs and checks endpoint curvatures as in upstream; it may reject
multi-turn or coincident-endpoint arcs. Prefer the six-column table
for exact persistence. Both APIs work on strings, so callers can
choose their own storage or I/O.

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
| `interpolate_with_curvatures` | Open, specified signed endpoint curvatures, free headings |
| `interpolate_with_endpoint_states` | Specified endpoint headings and curvatures, Hermite outer intervals |
| `interpolate_clamped` | Open, specified initial and final headings (P1-type) |
| `interpolate_periodic` | Closed, matching position, tangent and curvature (P2-type) |
| `from_samples` | Prescribed position, tangent and curvature at every waypoint |
| `interpolate_optimized` | Free open endpoint headings, minimizing one of the original P4–P9 objectives |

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
| Prescribed curvature | $\kappa_0^{\mathrm{start}}=\kappa_{\mathrm{start}},\quad\kappa_{n-1}^{\mathrm{end}}=\kappa_{\mathrm{end}}$ |
| Clamped (P1-type) | $\theta_0=\theta_{\mathrm{start}},\quad\theta_n=\theta_{\mathrm{end}}$ |
| Periodic (P2-type) | $\theta_0=\theta_n\pmod{2\pi},\quad\kappa_{n-1}^{\mathrm{end}}=\kappa_0^{\mathrm{start}}$ |

### Prescribing complete endpoint states

Upstream `ClothoidList::build_G2` with two endpoint poses and curvatures
first solves the clamped problem and then replaces the outer waypoint
intervals with three-clothoid G² Hermite fits. The Rust
`interpolate_with_endpoint_states` uses the same construction,
including the original interior single-clothoid intervals when the
clamped solver succeeds directly. Two points need only one G² Hermite
connection. In contrast, `interpolate_with_curvatures` leaves endpoint
headings free and solves the two nonzero curvature boundary equations
directly; it generalizes the natural boundary condition.

### Quasi-G² smoothing of an existing list

![Original and smoothed G1 clothoid lists through the same waypoints; the curvature profile changes from jumps to continuous joins](assets/quasi-g2-smoothing.svg)

The original authors' `smooth_quasi_G2` algorithm alternates odd and even
knots, holding neighboring headings fixed and refitting the two meeting
clothoids. At each join, the scalar equation is

$$
F_i(\theta_i)=\kappa_{i-1}^{\mathrm{end}}(\theta_i)
-\kappa_i^{\mathrm{start}}(\theta_i)=0.
$$

Rust uses a safeguarded Newton iteration with analytic curvature
sensitivities. It preserves waypoint positions and open endpoint
headings, includes the closing join for a G¹-closed list, and reports
the actual post-sweep residual
$\max_i |F_i(\theta_i)|$ in inverse length units.

```rust
use clothoid::{CompositeCurve, Point};

let points = [
    Point::new(0., 0.), Point::new(1., 0.5),
    Point::new(2.5, 1.2), Point::new(4., 0.3),
    Point::new(5., 0.6),
];
let list = CompositeCurve::interpolate_g1(&points).unwrap();
let smoothed = list.smooth_quasi_g2(100, 1e-9).unwrap();
assert!(smoothed.converged);
```

A finite sweep budget can leave a nonzero residual. The returned
list is validated as G¹ regardless of convergence, and its accumulated
arc lengths are rebuilt from the refitted segments.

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

## Variational spline objectives (P4–P9)

![Three optimized clothoid splines through identical waypoints, comparing their curvature profiles for length, bending energy and curvature-rate energy](assets/spline-optimization.svg)

*The waypoint positions and curvature-continuous joins are fixed
constraints. Changing the objective changes the endpoint headings
and curvature profile.*

The original library supports six variational targets for an
open, single-clothoid-per-interval spline. The Rust port follows
Bertolazzi and Frego's objective definitions in
[ClothoidListG2.cc](https://github.com/ebertolazzi/Clothoids/blob/dafdc29acee5c4f25e777c6cffe56ecb39b0ec11/src/ClothoidListG2.cc).

Let $L_i$ be segment lengths and $\kappa(s)$ the spline's signed
curvature. Both endpoint headings are free.

| Target | `SplineObjective` | Minimized quantity |
| --- | --- | --- |
| P4 | `EndpointCurvatureRate` | $\kappa'(0)^2+\kappa'(L)^2$ |
| P5 | `EndpointLength` | $L_0+L_{n-1}$ |
| P6 | `Length` | $\sum_i L_i$ |
| P7 | `BendingEnergy` | $\int_0^L\kappa(s)^2\,\mathrm{d}s$ |
| P8 | `CurvatureRateEnergy` | $\int_0^L\kappa'(s)^2\,\mathrm{d}s$ |
| P9 | `JerkEnergy` | $\int_0^L\bigl(\kappa(s)^4+\kappa'(s)^2\bigr)\,\mathrm{d}s$ |

P9 measures the squared jerk of an arc-length-parameterized curve:
$\mathbf r^{(3)}=\kappa'\mathbf N-\kappa^2\mathbf T$.
P3 is not supported by the pinned upstream variational solver and
is not exposed by this API.

### Exact segment integrals

For a clothoid of length $\ell$ and endpoint curvatures
$k_0,k_1$, write $m=(k_0+k_1)/2$ and $d=(k_1-k_0)/2$.
Linear curvature gives the closed-form contributions

$$
\begin{aligned}
\int_0^\ell\kappa^2\,\mathrm{d}s
&=\ell\left(m^2+\frac{d^2}{3}\right),\\
\int_0^\ell(\kappa')^2\,\mathrm{d}s
&=\frac{4d^2}{\ell},\\
\int_0^\ell\kappa^4\,\mathrm{d}s
&=\ell\left(m^4+2m^2d^2+\frac{d^4}{5}\right).
\end{aligned}
$$

The objective derivatives follow analytically from these formulas
and the implicit Fresnel derivatives of each segment.
No numerical quadrature or numerical differentiation is required
for the objective integrals and gradient.

### Two free variables, the same constraints

Upstream uses a general constrained nonlinear optimizer. The Rust
solver exploits the structure of the same problem: with the
endpoint headings $\mathbf e=(\theta_0,\theta_n)$ fixed, the
interior headings $\mathbf w=(\theta_1,\ldots,\theta_{n-1})$
satisfy the existing curvature-matching equations
$\mathbf C(\mathbf w,\mathbf e)=0$.

Within a regular branch, differentiate this system:

$$
\frac{\partial\mathbf C}{\partial\mathbf w}
\frac{\mathrm{d}\mathbf w}{\mathrm{d}\mathbf e}
=-\frac{\partial\mathbf C}{\partial\mathbf e}.
$$

Both sensitivity columns can be solved with the same tridiagonal
Jacobian used for the clamped spline. For the original objective
$F(\mathbf w,\mathbf e)$, the reduced gradient is

$$
\nabla_{\mathbf e}\widehat F
=\nabla_{\mathbf e}F+
\left(\frac{\mathrm{d}\mathbf w}{\mathrm{d}\mathbf e}\right)^{T}
\nabla_{\mathbf w}F.
$$

A bounded two-variable BFGS iteration with line search minimizes
the reduced objective, re-solving the interior equations at
each accepted step. All chord lengths are normalized by a
common scale to improve numerical conditioning, without changing
the minimizer.

The heading initialization and angle bounds follow upstream's
unwrapped chord directions $\omega_i$: interior guesses use
inverse-chord-length weighting and each bound interval extends
the adjacent chord-direction range by $0.99\pi$.
The reduced method requires a nonsingular interior solve;
difficult data or active interior angle bounds can cause a
failure rather than an invalid or nonstationary partial result.

### Using the optimizer

```rust
use clothoid::{ClothoidSpline, Point, SplineObjective};

let points = [
    Point::new(0., 0.),
    Point::new(1., 0.5),
    Point::new(2.5, 1.2),
    Point::new(4., 0.3),
    Point::new(5., 0.6),
];

let optimized = ClothoidSpline::interpolate_optimized(
    &points, SplineObjective::BendingEnergy,
).unwrap();
let energy = optimized.objective_value(SplineObjective::BendingEnergy).unwrap();
```

The returned spline retains `SplineMethod::SingleClothoid` and
one segment per waypoint interval. `objective_value` evaluates any
of the six targets in physical units, including on an existing
natural or clamped spline. For P4 and P5 the first and last stored
segments are counted separately, as in upstream.

These are local variational solutions, not a guarantee of a
globally optimal or self-intersection-free spline. The optimization
API does not invoke the three-arc Hermite fallback, since that
would change the constrained problem.

## Hermite fallback and limitations

If the single-arc nonlinear system does not converge, the port uses
a more flexible three-clothoid G² connection per interval with
locally estimated knot headings and curvatures. This preserves the
boundary conditions and waypoint interpolation when the fallback
succeeds. Inspect `method()` to distinguish `SingleClothoid`
from `Hermite`. Explicit waypoint states passed to `from_samples`
always use the Hermite method.

The nonlinear system, variational optimization and Hermite fallback
are bounded, and difficult, degenerate or extremely scaled data can
return an error. None guarantees a globally optimal spline or
absence of self-intersections.

The clamped, periodic and variational cases have been compared with
the original P1/P2 and P4–P9 solvers; see
[upstream-comparison.md](upstream-comparison.md).

## Please cite the original authors

If you use these spline algorithms, please cite **Enrico Bertolazzi and
Marco Frego**, especially [Interpolating clothoid splines with curvature
continuity (2018)](https://doi.org/10.1002/mma.4700),
[G¹ fitting with clothoids (2015)](https://doi.org/10.1002/mma.3114)
and [On the G² Hermite interpolation problem with clothoids
(2018)](https://doi.org/10.1016/j.cam.2018.03.029).
See the [full acknowledgements and references](credits.md) and
[extensible BibTeX bibliography](../CITATION.bib).
