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
| BiarcList | `BiarcSpline`, `CompositeCurve` | Explicit/estimated headings; paper P1–P3 open and periodic fits | Shared append and range-query operations |
| ClothoidList | `CompositeCurve`, `ClothoidSpline` | G¹/G² representation, waypoint and endpoint-state fits, variational splines, quasi-G² smoothing | Core construction and data access covered |
| Dubins | `Dubins` | Six-family length minimization and heading gradient | Range-angle inspection implemented |
| Dubins3p | `Dubins3p` | Configurable sampling, refined free-heading optimization, range angles and ellipse candidates | Individual pattern/bracketing/trichotomy variants not separately exposed |
| PolyLine | `PolyLine` | Construction, approximation, transformations, projection and intersection | Append and shared conversions available |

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
| Closed curves | Periodic spline construction, explicit wrapped sampling and closed-range trimming |
| ISO/SAE offsets | ISO regular and cusp-aware offset geometry; SAE follows by negating distance; disconnected corner offsets remain explicit errors |
| Bounding box, tangent triangles, AABB search | Implemented; triangle geometry is currently internal rather than an independent public type |
| Closest point, projection, distance, intersection | Implemented with global arc-length parameters, restricted segment/arc-length projection, normal-coordinate queries and collision predicates |
| Overlap | Non-isolated overlap is reported explicitly; boolean collision includes overlap |
| Node data (STK/XY), adaptive sampling and table export/save/load | Node access, curvature-profile integration, adaptive base/ISO sampling, both upstream text formats, validated appends |

The audit distinguishes implemented mathematical behavior from
direct API compatibility. For example, the Rust offset query returns
the offset's own arc length rather than the original C++ base
parameter, with explicit conversion between both. The Rust project
uses validated curve values, explicit mutable appends, and shared
geometry for mixed-family queries instead of a C++ virtual base-class
hierarchy.

## Recommended remaining work before release

1. **Core constructors — completed:** forward clothoid fitting,
   circle/biarc three-point fitting and G¹ waypoint construction.
2. **Public differential geometry and diagnostics — completed:**
   analytic derivatives, extrema, curvature integrals and first/second
   fit sensitivities.
3. **List and query completion — completed:** prescribed endpoint-state
   and curvature spline construction, range-restricted projection,
   collision predicates, closed-domain behavior and quasi-G² smoothing.
4. **Method-level and format audit — completed:** range-angle
   inspection, ellipse candidates, curvature profiles, nodes, append
   operations, adaptive sampling and upstream text formats. See the
   deliberate scope decisions below.
5. **Release hardening — local release candidate complete:** expanded
   independent and extreme-scale corpora, optimized evaluation and
   queries, representative benchmark comparisons, verified local 1.88
   and stable builds, packaging and scientific credit. Cross-platform
   CI and publication remain release gates; see the [release guide](release.md).

## Deliberate scope for the initial native Rust release

The functional inventory is now complete for the planned core port,
not a line-for-line reimplementation of the C++ interface. The
remaining differences are explicitly recorded:

| Upstream surface | Rust release decision |
| --- | --- |
| Dubins3p pattern search, trichotomy and bracketing combinations | The default refined periodic search solves the same free-heading problem; configurable sampling and the separate ellipse construction are exposed. Individual optimization-strategy switches and evaluation counters are not reproduced. |
| ClothoidList raw-array building and Ruby export | Use the checked curvature-profile constructor or exact six-column table. The upstream raw builder does not divide the curvature difference by interval length; it is not reproduced as-is. |
| Triangle2D and mutable AABB internals | Tangent triangles remain internal to the tested query algorithms; the immutable AABB hierarchy and bounding boxes have public APIs. |
| Family-specific conversions, append overloads and status codes | Use the shared positive-length composite representation and checked append, `Result` or `Option`, avoiding duplicate virtual dispatch overloads. |
| C++ compatibility aliases, pointer-array access, language bindings and optimizer/debug settings | Not part of the dependency-free native Rust crate's initial scope. |

Both upstream list persistence formats are supported; the
six-column table is the preferred lossless representation. Endpoint
records are refit and may reject winding arcs. Range-angle roots are
returned sorted and deduplicated, unlike the raw upstream arrays.

The original library is the reference for identifying gaps.
Additional optimizations, wrappers and integration features can be
considered separately after core parity.
