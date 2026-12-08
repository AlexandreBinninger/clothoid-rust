# Geometric operations and queries

Part of the native Rust **port of the original
[Clothoids](https://github.com/ebertolazzi/Clothoids)** library by
**Enrico Bertolazzi and Marco Frego**. Their numerical geometry
research, including work with Paolo Bevilacqua and Francesco Biral,
is the scientific foundation of this port. The implementations in
this chapter are Rust-native adaptations; full upstream algorithm
and API parity is still a goal.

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
`CompositeOffsetCurve` represent regular offsets parameterized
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
Offsets with a cusp or numerically collapsed speed return
`Error::SingularOffset`; unrestricted base-parameter position
evaluation remains available. Composite offset joins are validated
for position and tangent. $G^0$ corners and orientation flips require
separate corner treatments and are not silently connected.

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
For general clothoids this initial port uses a bounded global
branch-and-bound search with local refinement. For an interval of
length $h$ and maximum absolute curvature $K$, its deviation from
the linearly parameterized chord $\boldsymbol{\ell}(s)$ satisfies

$$
\lVert\mathbf r(s)-\boldsymbol{\ell}(s)\rVert_2
\le \min\!\left(\frac{Kh^2}{8},\frac{h}{2}\right).
$$

These geometric bounds give conservative distance lower bounds.
Newton refinement solves the orthogonality equation

$$
\bigl(\mathbf r(s)-\mathbf q\bigr)\cdot\mathbf T(s)=0
$$

for candidate interior minimizers.

The default distance tolerance is $10^{-10}L$,
subject to a floating-point allowance. The explicit
`project_with_tolerance` accepts a positive absolute tolerance.
A bounded search returns `QueryLimit` if it cannot resolve the
minimum, rather than reporting an unverified partial result.
This is a distance-accuracy criterion, not a universal arc-length
error bound (a flat or multiple minimum can be ill-conditioned).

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
intervals. For two general arcs, conservative chord boxes and
chord distance prune parameter rectangles. Newton refinement
solves the two position equations

$$
\mathbf r_1(s)=\mathbf r_2(t),
\qquad (s,t)\in[0,L_1]\times[0,L_2].
$$

Small tangent cones certify
uniqueness for ordinary transverse contacts; subdivision also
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

Composite curves now use a lazily built AABB hierarchy for
best-first projection and dual-tree intersection traversal.
The index is cached and reused across queries, preserving global
arc-length parameters. See [spatial.md](spatial.md) for the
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
directions. It is an initial $G^1$ interpolation implementation, not
the complete variational biarc-spline optimization from the
original project.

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
