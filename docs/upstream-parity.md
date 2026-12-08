# Upstream feature-parity audit

This is an architectural and functional inventory of the Rust **port**
against the original Clothoids C++ library by **Enrico Bertolazzi and
Marco Frego**, with credit to the original contributors. It is based
on the pinned reference revision
[`dafdc29a`](https://github.com/ebertolazzi/Clothoids/tree/dafdc29acee5c4f25e777c6cffe56ecb39b0ec11),
not a claim of compatibility with every API or later revision.

The goal is equivalent mathematical functionality in a Rust-native API.
Raw C++ pointer interfaces, mutable configuration and language bindings
are not prerequisites for a native crate release.

## Curve families

The upstream [CurveType enumeration](https://github.com/ebertolazzi/Clothoids/blob/dafdc29acee5c4f25e777c6cffe56ecb39b0ec11/src/Clothoids.hh)
contains nine families. Each now has a Rust representation.

| Upstream family | Rust counterpart | Core functionality | Remaining distinct methods |
| --- | --- | --- | --- |
| LineSegment | `Clothoid::segment` | Exact line evaluation, queries and two-position constructor | None for core construction |
| CircleArc | `Clothoid::circle_arc` | Exact arc evaluation, queries, G¹ initial-pose and ordered three-point fitting | Core constructors covered |
| ClothoidCurve | `Clothoid` | Fresnel evaluation, G¹/forward fit, first/second fit sensitivities, geometric queries | Core fitting covered |
| Biarc | `Biarc` | Balanced endpoint-pose and three-point fits | Core constructors covered |
| BiarcList | `BiarcSpline`, `CompositeCurve` | Explicit/estimated headings; paper P1–P3 open and periodic fits | Incremental list-building and specialized range queries |
| ClothoidList | `CompositeCurve`, `ClothoidSpline` | G¹/G² representation, explicit/estimated G¹ waypoint fits, G² Hermite and splines | Endpoint-curvature-only boundary construction, quasi-G² smoothing |
| Dubins | `Dubins` | Six-family length minimization and heading gradient | Public range-angle inspection |
| Dubins3p | `Dubins3p` | One-degree sampling and refined free-heading optimization | Separate upstream pattern/bracketing/trichotomy and ellipse modes |
| PolyLine | `PolyLine` | Construction, approximation, transformations, projection and intersection | Incremental append API and direct convenience conversions |

The [reference comparison report](upstream-comparison.md) records
frozen numerical corpora for each implemented solver. Representing
all nine families does **not** mean every construction is implemented.

## Cross-cutting API inventory

| Capability | Current port state |
| --- | --- |
| Position, heading, curvature, tangent, normal and length | Available through `ArcLengthCurve` and sampled states |
| Higher position/tangent/normal derivatives (through third order), including ISO variants | Available on primitive and composite geometry, with explicit base-parameter ISO derivatives |
| Fresnel integrals and moments | Native Rust generalized integrals and first two weighted moments, independently tested |
| G¹ and G² Hermite interpolation | Single clothoid, two and three clothoids, fixed outer lengths, and clothoid–line–clothoid |
| G² spline objectives | P1/P2 and P4–P9 implemented; P3 is unsupported in the pinned C++ solver |
| Heading/curvature extrema, variation and integrated energy | Exposed on individual clothoids, including exact bending, jerk and snap integrals |
| Rigid transforms, uniform scaling, trim and reversal | Available on primitive and composite geometry; specialized types delegate through their composite forms |
| Closed curves | Periodic spline construction; generic wraparound arc-length and closed-range trimming semantics are not exposed |
| ISO/SAE offsets | ISO regular and cusp-aware offset geometry; SAE follows by negating distance; disconnected corner offsets remain explicit errors |
| Bounding box, tangent triangles, AABB search | Implemented; triangle geometry is currently internal rather than an independent public type |
| Closest point, projection, distance, intersection | Implemented with global arc-length parameters; restricted segment/arc-length projection, `findST1` status semantics and direct collision predicates remain gaps |
| Overlap | Non-isolated overlap is reported explicitly; boolean collision semantics could wrap this safely |
| Node data (STK/XY), adaptive sampling and table export/save/load | Existing segment/waypoint access, examples and polyline approximation cover the fundamentals; upstream-specific convenience and file formats are not yet exposed |

The audit distinguishes implemented mathematical behavior from
direct API compatibility. For example, the Rust offset query returns
the offset's own arc length rather than the original C++ base
parameter, with explicit conversion between both. The Rust project
uses immutable curve values and shared geometry for mixed-family
queries instead of a C++ virtual base-class hierarchy.

## Recommended remaining work before release

1. **Core constructors — completed:** forward clothoid fitting,
   circle/biarc three-point fitting and G¹ waypoint construction.
2. **Public differential geometry and diagnostics — completed:**
   analytic derivatives, extrema, curvature integrals and first/second
   fit sensitivities.
3. **List and query completion:** add prescribed endpoint-curvature
   spline construction, range-restricted projection, collision
   predicates, closed-domain behavior and quasi-G² smoothing.
4. **Method-level and format audit:** decide whether to expose every
   Dubins3p method and upstream persistence format; do not promise
   functions declared but unsupported at the pinned revision.
5. **Release hardening:** broaden extreme-scale/reference corpora,
   benchmark representative workloads, confirm the pinned MSRV and
   stable builds across platforms, and review crate packaging,
   licensing and citations.

The original library is the reference for identifying gaps.
Additional optimizations, wrappers and integration features can be
considered separately after core parity.
