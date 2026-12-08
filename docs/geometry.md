# Geometric operations and queries

Part of the native Rust **port of the original
[Clothoids](https://github.com/ebertolazzi/Clothoids)** library by
**Enrico Bertolazzi and Marco Frego**. Their numerical geometry
research, including work with Paolo Bevilacqua and Francesco Biral,
is the scientific foundation of this port. Projection and intersection
now follow the corresponding upstream algorithms for base curves,
with Rust-native numerical safeguards. Regular offset queries also
follow upstream's triangle-based methods, including piecewise
handling of singular offsets. Full API parity remains a goal.

## Transformations and trimming

![A clothoid with its axis-aligned bounding box, left-hand parallel offset and point projection](assets/geometry-detail.svg)

*The same base curve supports geometric operations, proximity queries
and derived parallel curves.*

Clothoids and composite curves expose non-mutating methods:

```rust
use clothoid::{Clothoid, Point, Pose};

let c = Clothoid::new(Pose::new(0., 0., 0.1), -0.2, 0.15, 6.).unwrap();
let c = c.translated(1., 2.).unwrap();
let c = c.rotated(0.2, Point::default()).unwrap();
let c = c.scaled(2., Point::default()).unwrap();
let (left, right) = c.split_at(3.).unwrap();
```

Uniform scaling requires $f>0$. About a fixed point $\mathbf{c}$,
the geometry and parameters transform as

$$
\begin{aligned}
\widetilde{\mathbf r}(fs)
&=\mathbf c+f\bigl(\mathbf r(s)-\mathbf c\bigr),\\
\widetilde L&=fL,\qquad
\widetilde\kappa_0=\frac{\kappa_0}{f},\qquad
\widetilde\kappa'=\frac{\kappa'}{f^2}.
\end{aligned}
$$

Rotation is counterclockwise about the supplied center. Trimming to
$[s_a,s_b]$ replaces the initial state by the sample at $s_a$,
preserves curvature rate and sets $\widetilde L=s_b-s_a$. A single clothoid can have zero length; a composite
requires a nonempty interval. Composite transformations validate
continuity again, and spline transformations retain the original
waypoint structure and update their global arc-length parameters.
For other composite curve types, use their `as_composite` API.

## Bounding boxes

`bounding_box()` returns an axis-aligned `BoundingBox` with
`min()`, `max()`, `width()`, `height()`, inclusive containment,
box intersection, union, expansion and point-distance operations.

The tangent is the derivative of position:

$$
x'(s)=\cos\theta(s),\qquad y'(s)=\sin\theta(s).
$$

Interior coordinate extrema therefore occur at the cardinal headings
$\theta(s)=m\pi/2$, $m\in\mathbb Z$. Split at any inflection, so heading and absolute
curvature vary monotonically on each interval. Between successive
extrema of the same type, the integral over a full turn has a fixed
sign because the reciprocal of absolute curvature is monotone.
Thus the extrema of an axis over that interval are attained at the
endpoints or the first/last crossing of each cardinal heading.

The implementation inverts the integrated linear curvature law
using a stable quadratic formula rather than sampling over all
turns. It then pads the bounds outwards for binary64 rounding.
Extremely large phase coefficients receive an additional allowance
for the sensitivity of scaled Fresnel evaluation to rounding;
these extreme bounds can be wider than the geometric extrema.
Composite boxes are unions of segment boxes.

## Parallel offsets

The ISO convention of the original library is used: a positive
offset $d$ is to the left of the traversal.

```rust
let p = c.offset_position_at(1., 0.2).unwrap(); // base arc length
let offset = c.offset(0.2).unwrap();
let p = offset.position_at(offset.length() / 2.).unwrap(); // offset arc length
```

With unit tangent $\mathbf T(s)$ and left normal $\mathbf N(s)$,

$$
\mathbf r_d(s)=\mathbf r(s)+d\mathbf N(s),\qquad
\mathbf r_d'(s)=\bigl(1-d\kappa(s)\bigr)\mathbf T(s).
$$

The offset generally is **not a clothoid**. `OffsetCurve` and
`CompositeOffsetCurve` represent offsets parameterized
by their own arc length

$$
s_d(s)=\int_0^s \lvert1-d\kappa(t)\rvert\,\mathrm{d}t.
$$

This speed is linear on each regular segment, so the mapping can be
integrated and inverted analytically. Signed curvature, measured
along the resulting traversal, is

$$
\kappa_d(s_d(s))=\frac{\kappa(s)}{\lvert1-d\kappa(s)\rvert}.
$$

The tangent reverses if $1-d\kappa(s)<0$.
The strict `offset` constructor still rejects a cusp or numerically
collapsed speed with `Error::SingularOffset`. The opt-in
`offset_with_cusps` constructor supports these geometries as explained
below. Composite offsets never silently bridge disconnected corners.

### Singular and piecewise offsets

![A computed offset cusp, the signed speed law, and a collapsed circle](assets/singular-offsets.svg)

When the signed speed $q(s)=1-d\kappa(s)$ vanishes, the offset arc
length is still well-defined:

$$
s_d(s)=\int_0^s\lvert 1-d(\kappa_0+\kappa' u)\rvert\,du.
$$

For a nonzero curvature rate, an interior cusp can occur at

$$
s_* = \frac{1/d - \kappa_0}{\kappa'}.
$$

Since $q$ is affine, its root splits the offset into two branches of
constant orientation. The arc-length integral is quadratic on each;
the inverse uses the same stable linear-speed inverse as the regular
offset. If the base is a circle and $d$ is its signed radius, the
entire interval has zero speed and collapses to the center.

`offset_with_cusps` returns a `CompositeOffsetCurve`, with
`singular_parameters()` identifying the global offset arc lengths of
cusps, collapsed intervals and nondifferentiable joins. At these
parameters, `position_at` works, while `sample` (tangent and
curvature) returns `Error::SingularOffset`. If several base
parameters map to a collapsed point, `base_parameter` chooses the
earliest preimage. Dimensionless speeds within $16\epsilon_{\mathrm{mach}}$
of zero are treated as numerically zero.

```rust
use clothoid::{Clothoid, Point, Pose};

let base = Clothoid::new(Pose::default(), 0., 1., 2.).unwrap();
let offset = base.offset_with_cusps(1.).unwrap();
assert_eq!(offset.singular_parameters(), &[0.5]);
let cusp = offset.position_at(0.5).unwrap();
let closest = offset.project(Point::new(0.5, 1.1)).unwrap();
```

The existing AABB and narrow-phase algorithms run on the individual
constant-orientation branches, evaluate the cusp as a candidate
endpoint, and merge duplicate contacts at the same offset parameters.
A collapsed arc is treated as a point for queries. At a
nondifferentiable point, the projection's lateral component is based
on a branch's one-sided normal (or the base start normal for a
collapsed branch); it is not an intrinsic signed distance there.

A $G^1$ curvature jump can reverse the offset tangent without a
zero speed inside either segment. Such continuous joins are marked
singular as well. A $G^0$ corner with disconnected shifted endpoints
returns `DiscontinuousJoin`; no round, bevel or miter connector is
implicitly added.

### Querying offsets

Both `OffsetCurve` and `CompositeOffsetCurve` expose `project`,
`distance_to`, `intersections`, `project_with_tolerance` and
`intersections_with_tolerance`.

```rust
use clothoid::{Clothoid, Point, Pose};

let base = Clothoid::new(Pose::new(0., 0., 0.1), -0.2, 0.15, 6.).unwrap();
let parallel = base.offset(0.2).unwrap();
let projection = parallel.project(Point::new(2., 1.)).unwrap();
let base_s = parallel.base_parameter(projection.s).unwrap();

let line = Clothoid::segment(Pose::new(3., -2., 1.57), 5.).unwrap();
let contacts = parallel.intersections(&line.offset(0.).unwrap()).unwrap();
```

Unlike upstream's ISO methods, which report base parameters, Rust
returns arc lengths on the **offset itself**. Use `base_parameter`
to recover a base parameter, and `offset_parameter` for the reverse
conversion. These methods also support global parameters on composites.
The reported lateral component is measured along the left normal of
the offset traversal, including when its tangent reverses. Use a zero
offset to query against an unshifted clothoid.

For regular offsets the tangent direction differs from the base
tangent by a constant angle ($0$ or $\pi$). Thus the same inflection
and heading cuts used by the original bounding-triangle algorithm
apply. Projection uses an AABB tree over these triangles, followed by
osculating-circle iteration from the midpoint of each candidate
subarc, as in upstream's `closest_point_internal`. Intersections
use the corresponding triangle overlap and Newton algorithm.

The Rust solver works directly in the offset arc length $s_d$ with
unit tangent and curvature $\kappa_d$. This avoids the signed-speed
ambiguity in the upstream implementation and also works when
$1-d\kappa(s)<0$. Exact line and circle offsets retain their analytic
special cases. The conservative subdivision fallback handles
ambiguous local iterations, tangencies and boundary minima.

## Closest-point projection and distance

```rust
let projection = c.project(Point::new(2., 1.)).unwrap();
println!("s={}, distance={}", projection.s, projection.distance);
```

Given a query point $\mathbf q$, projection minimizes distance over
the finite arc:

$$
s_* \in \operatorname*{arg\,min}_{0\le s\le L}
\lVert\mathbf r(s)-\mathbf q\rVert_2.
$$

The result includes the global parameter $s_*$, the point
$\mathbf r(s_*)$, Euclidean distance and signed left-normal
component of the displacement. Endpoint minimizers need not be
orthogonal.

Lines and ordinary circular arcs have analytical solutions.
For general clothoids, the port follows Frego and Bertolazzi's 2019
projection algorithm, implemented upstream in
[ClothoidDistance.cc](https://github.com/ebertolazzi/Clothoids/blob/dafdc29acee5c4f25e777c6cffe56ecb39b0ec11/src/ClothoidDistance.cc).

1. Split at the inflection, if present, and orient each piece toward
   increasing absolute curvature.
2. Near the inflection, transform to the standard Euler spiral.
   The limiting point is $(1/2,1/2)$ in canonical Fresnel coordinates;
   the query's radius about this point identifies the relevant turns.
3. Far from the inflection, use the quasi-circular case. Endpoint
   osculating circles identify the first or last turn to search, or
   split the heading range in half if neither test applies.
4. On each selected window, project iteratively onto the osculating
   circle, using endpoint distance derivatives to choose starting
   points.

The transition to the quasi-circular case uses the upstream threshold

$$
K_{\mathrm{qc}}=\sqrt{8\pi\,\lvert\kappa'\rvert}.
$$

For the local iteration, define
$b=(\mathbf r(s)-\mathbf q)\cdot\mathbf T(s)$ and
$a=(\mathbf r(s)-\mathbf q)\cdot\mathbf N(s)$.
When $1+2a\kappa(s)>0$, the osculating-circle step is

$$
\Delta s=-\frac{b}{1+a\kappa(s)}
\operatorname{atanc}\!\left(\frac{b\kappa(s)}{1+a\kappa(s)}\right),
\qquad
\operatorname{atanc}(u)=\frac{\arctan u}{u}.
$$

Here $\operatorname{atanc}(0)=1$; the other branch uses the full
two-argument arctangent to handle the correct circle quadrant.
The result is checked for stationarity and compared with endpoints.
If the reduction or local iteration fails, the bounded
branch-and-bound solver remains available. Explicit tolerance
queries use this verification path in the selected windows.

For an interval of length $h$ and maximum absolute curvature $K$,
its deviation from the linearly parameterized chord
$\boldsymbol{\ell}(s)$ satisfies

$$
\lVert\mathbf r(s)-\boldsymbol{\ell}(s)\rVert_2
\le \min\!\left(\frac{Kh^2}{8},\frac{h}{2}\right).
$$

These geometric bounds give conservative distance lower bounds.
Local refinement solves the orthogonality equation

$$
\bigl(\mathbf r(s)-\mathbf q\bigr)\cdot\mathbf T(s)=0
$$

for candidate interior minimizers.

The default tolerance scale is $10^{-10}L$, subject to a
floating-point allowance. The direct upstream-style solver is used
by `project` when its local iterations converge. The explicit
`project_with_tolerance` accepts a positive absolute tolerance and
uses the bounded distance search. That search returns `QueryLimit`
if it cannot resolve the minimum. This is a distance-accuracy
criterion, not a universal arc-length error bound (a flat or
multiple minimum can be ill-conditioned).

## Intersections

```rust
let hits = c.intersections(&other).unwrap();
for hit in hits {
    println!("s={}, other_s={}, residual={}", hit.s, hit.other_s, hit.residual);
}
```

Intersections contain both arc-length parameters and the midpoint
of the two contact positions, with their residual. Lines and
circle-circle intersections have analytical special cases;
line-clothoid contacts are isolated by monotone signed-distance
intervals. For two general arcs, the port follows the bounding-triangle
approach of Bertolazzi, Bevilacqua and Frego (2020), implemented upstream
in [Clothoid.cc](https://github.com/ebertolazzi/Clothoids/blob/dafdc29acee5c4f25e777c6cffe56ecb39b0ec11/src/Clothoid.cc).

Each arc is split at inflections and partitioned into monotone-turn
subarcs with a heading change of at most $\pi/18$ (ten degrees).
The endpoints and the intersection of their tangent lines form a
bounding triangle. For endpoints $\mathbf p,\mathbf q$ with
tangents $\mathbf u,\mathbf v$, the third vertex is

$$
\mathbf w=\mathbf p+\alpha\mathbf u,\qquad
\alpha=\frac{(\mathbf q-\mathbf p)\times\mathbf v}
{\mathbf u\times\mathbf v}.
$$

For turns of at most one degree, where the tangent intersection is
ill-conditioned, Rust uses the conservative chord envelope instead
of upstream's approximate vertex. A subarc AABB tree finds candidate
pairs, and a triangle separating-axis test rejects disjoint pairs.
Starting at the midpoint parameters, Newton refinement solves

$$
\mathbf r_1(s)=\mathbf r_2(t),
\qquad (s,t)\in[0,L_1]\times[0,L_2].
$$

Small tangent cones certify
uniqueness for ordinary transverse contacts; chord-bound subdivision
remains a fallback and also
supports tangential contacts at a coarser parameter resolution.

The tolerance is spatial (default
$\varepsilon=10^{-10}\max(L_1,L_2)$). Near contacts within that
tolerance can be accepted; closely spaced tangencies may merge
at a parameter scale of $\sqrt{\varepsilon\max(L_1,L_2)}$. Distinct visits at different curve parameters
are retained. Detected overlaps return `NonIsolatedIntersection`
because they are not isolated points. Difficult, near-coincident,
or extremely oscillatory queries can reach `QueryLimit`. This is
not an exact topological predicate or a guarantee of complete
intersection resolution for arbitrarily ill-conditioned input.

Composite curves use a lazily built segment-level AABB hierarchy for
best-first projection and dual-tree intersection traversal.
The segment index is cached and reused across queries, preserving
global arc-length parameters. Individual curve–curve intersections
build their triangle indices on demand; unlike the upstream mutable
curve type, Rust's small `Copy` clothoid does not cache those indices.
Regular offsets use the same subarc algorithm; their segment and
triangle indices are currently constructed per query. Singular
offsets remain outside the regular offset API.
See [spatial.md](spatial.md) for the
implementation, API and measured performance on large splines.

## Biarcs and biarc splines

`Biarc::fit_g1(start,end)` implements the balanced equal-chord
construction from Bertolazzi and Frego's 2019 biarc paper. In the
chord frame, let $\phi_0$ and $\phi_1$ be the endpoint angles.
The join tangent $\phi_*$ and equal chord length $d_c$ are

$$
\phi_*=-\frac{\phi_0+\phi_1}{2},\qquad
d_c=\frac{D}{2\cos((\phi_0-\phi_1)/4)},
$$

where $D$ is the overall chord length. Arc lengths and signed
curvatures follow from stable sinc formulas.
The result is validated at the endpoint and join. Some degenerate
backward directions have no finite balanced solution and return
an error.

`BiarcSpline::from_poses` joins biarcs through explicit tangent
poses; `interpolate` estimates tangents from adjacent chord
directions, matching the local initialization of the pinned C++ library.

### Variational interpolation

The three optimization objectives from Bertolazzi, Frego and Biral's
[2021 paper](https://doi.org/10.14733/cadaps.2021.66-85) are implemented
in `BiarcSpline::interpolate_optimized`. Unlike local interpolation,
all waypoint headings (including both boundary headings) are free.

![Optimized biarc curves and their constant-curvature arc profiles](assets/biarc-optimization.svg)

| Paper target | Rust objective | Functional |
| --- | --- | --- |
| P1 | `BiarcObjective::Length` | $\int_0^L 1\,ds$ |
| P2 | `BiarcObjective::AbsoluteCurvature` | $\int_0^L \lvert\kappa(s)\rvert\,ds$ |
| P3 | `BiarcObjective::BendingEnergy` | $\int_0^L \kappa(s)^2\,ds$ |

For one waypoint interval, take

$$
u=\frac{3\phi_0+\phi_1}{4},\qquad
v=\frac{\phi_0+3\phi_1}{4},\qquad
\beta=\frac{\phi_0-\phi_1}{4}.
$$

With $d_c=D/(2\cos\beta)$ and $\operatorname{sinc}(x)=\sin(x)/x$,
the local objective contributions are

$$
\begin{aligned}
T_1 &= d_c\left(\frac{1}{\operatorname{sinc}(u)}
                 +\frac{1}{\operatorname{sinc}(v)}\right),\\
T_2 &= 2(\lvert u\rvert+\lvert v\rvert),\\
T_3 &= \frac{4}{d_c}(u\sin u+v\sin v).
\end{aligned}
$$

The solver sums these contributions over the intervals, unwraps
adjacent chord headings, and constrains each waypoint tangent to lie
within $\pi$ radians of both adjacent chords (with a small numerical
inset). For P2 it successively smooths $\lvert x\rvert$ as
$\sqrt{x^2+\varepsilon^2}$, ending at $\varepsilon=10^{-6}$ radians.
The public `objective_value` always evaluates the exact arc integrals.

Analytic gradients and a tridiagonal Hessian yield linear-time
Newton systems and linear storage in the number of waypoints. A
damped, bound-constrained line search seeks a local minimum without
the paper's external nonlinear-programming dependency. Exactly
reversing adjacent chords are rejected. Curvature is piecewise constant
and generally discontinuous at arc joins, unlike a $G^2$ clothoid spline.

### Periodic interpolation

For closed waypoint data, `BiarcSpline::interpolate_periodic`
minimizes the same three targets with one shared tangent at the seam.
Pass at least three points; appending the first point again is optional.

![Closed biarc spline and the cyclic Hessian structure](assets/biarc-periodic.svg)

If the polygon's unwrapped chord angles make $m$ complete turns,
the closing tangent is constrained by

$$
\theta_N = \theta_0 + 2\pi m.
$$

The final waypoint parameter equals the total length; its position and
tangent agree with the first waypoint. This enforces $G^1$ continuity,
not curvature continuity. The last interval contributes to both the
first and last rows of the Hessian, producing a cyclic tridiagonal
matrix instead of the open tridiagonal matrix. A scalar Schur
complement and two ordinary tridiagonal solves preserve $O(N)$
time and storage per Newton step.

The pinned C++ `BiarcList` implements the local initial guess, not
the paper's variational solver. The Rust optimization is an independent
adaptation of the authors' published formulation; its arc geometry
is checked against the original library. See the
[comparison report](upstream-comparison.md#variational-biarcs).

## Restricted list queries and closed domains

A bounded nearest-point search minimizes

$$
\min_{s\in[a,b]}\|\mathbf C(s)-\mathbf q\|.
$$

`Clothoid::project_in_range` and `CompositeCurve::project_in_range`
clip the active intervals before projection, including both endpoints.
The list operation returns a `SegmentProjection` with the original
segment index and global arc length, not a parameter relative to the
trimmed interval. Equal endpoints select one point. The inclusive
index-based `project_in_segments` searches entire selected segments.

```rust
use clothoid::{Clothoid, CompositeCurve, Continuity, Point, Pose};

let a = Clothoid::segment(Pose::new(0., 0., 0.), 2.).unwrap();
let b = Clothoid::segment(a.end().unwrap().pose, 3.).unwrap();
let list = CompositeCurve::new([a, b], Continuity::G2).unwrap();
let hit = list.project_in_range(Point::new(4., 1.), 0.5, 3.).unwrap();
assert_eq!(hit.segment_index, 1);
assert_eq!(hit.projection.s, 3.);
```

Descending range endpoints or indices traverse the seam only for a
geometrically closed list. Ordinary arc-length sampling remains strict.
`sample_wrapped` explicitly evaluates a closed list at
$s\bmod L$; `trimmed_closed` permits a seam-crossing trim when the
closing join satisfies the list's continuity requirement.

`find_st` and `find_st_in_segments` implement normal-coordinate
queries inspired by upstream `findST1`, accepting only a selected
segment's orthogonal closest point. A nonorthogonal boundary minimum
does not satisfy $\mathbf q=\mathbf C(s)+t\mathbf N(s)$ and is therefore
not accepted. Unlike the pinned C++ legacy boolean implementation,
Rust returns `None` if no selected segment meets that criterion.

Use `collides` or `collides_with_tolerance` when only a boolean answer
is needed. They include non-isolated overlap as a collision; the
isolated-intersection API continues to report it explicitly as an error.
Composite base and offset curves can stop the AABB traversal after
the first confirmed intersecting or overlapping segment pair.
Numerical limits remain errors rather than silently returning false.

## Adaptive sampling

![Uniform and adaptive sample points on the same clothoid](assets/adaptive-sampling.svg)

The upstream optimized sampler varies its arc-length step with
curvature. The Rust `adaptive_parameters(max_step, max_angle)` API
conservatively bounds both step length and total heading variation.
For ISO offsets, `offset_adaptive_parameters(distance, max_step, max_angle)`
returns the base arc-length coordinates. If $d$ is the signed offset,
a parameter interval of length $h$ satisfies

$$
\ell_{\mathrm{offset}}\le h\max_{s\in[a,b]}|1-d\kappa(s)|,
\qquad
\Delta\theta_{\mathrm{total}}\le h\max_{s\in[a,b]}|\kappa(s)|.
$$

Both maxima occur at an endpoint because curvature is linear.
Bisection enforces both bounds, with explicit cuts at inflections
and offset cusps. Composite sampling retains segment joins; a
disconnected offset corner is not connected by an arbitrary chord.
The output is bounded in size and includes the original endpoints.

## Validation and citations

The test suite includes analytical line/circle cases, inflections,
multi-turn bounds, offset singularities, tangential contacts,
overlaps, and upstream comparison fixtures for geometry and biarcs.
See [upstream-comparison.md](upstream-comparison.md).

**Please cite the original research** when using this port, in
particular:

- Marco Frego and Enrico Bertolazzi, [Point-Clothoid Distance and Projection Computation](https://doi.org/10.1137/18M1200439), 2019.
- Enrico Bertolazzi, Paolo Bevilacqua and Marco Frego, [Efficient intersection between splines of clothoids](https://doi.org/10.1016/j.matcom.2019.10.001), 2020.
- Enrico Bertolazzi and Marco Frego, [A Note on Robust Biarc Computation](https://doi.org/10.14733/cadaps.2019.822-835), 2019.
- Enrico Bertolazzi, Marco Frego and Francesco Biral, [Interpolating Splines of Biarcs from a Sequence of Planar Points](https://doi.org/10.14733/cadaps.2021.66-85), 2021.

See the [complete original author credits](credits.md) and
[BibTeX bibliography](../CITATION.bib).
