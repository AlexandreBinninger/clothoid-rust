# Roadmap

This is the roadmap for the native Rust **port of the original
[Clothoids](https://github.com/ebertolazzi/Clothoids) library by Enrico
Bertolazzi and Marco Frego**. Their research and implementation are the
foundation of this project. The intended architecture is native Rust,
rather than a C++ FFI wrapper; upstream is the reference for mathematical
capabilities and numerical behavior.

## Phase 1 — Core geometry

- [x] Cargo library and basic CI
- [x] Plain `f64` point and pose types
- [x] Validated, immutable clothoid parameters
- [x] Arc-length evaluation, including exact line and circle special cases
- [x] Tangent, normal, curvature and reversal
- [x] Initial single-clothoid G¹ fitting
- [x] Analytical, Fresnel reference and geometric regression tests
- [x] Benchmark current evaluation and fitting

Source layout:

- `src/curve.rs`: public basic geometry and evaluation
- `src/fresnel.rs`: generalized Fresnel integral and moment evaluation
- `src/fit.rs`: normalized G¹ interpolation solver and curvature derivatives
- `src/forward.rs`: prescribed-start-curvature forward interpolation
- `src/constructors.rs`: two-point line and circle / three-point circle fitting
- `src/differential.rs`: analytic curve derivatives and integral diagnostics
- `src/g2.rs`: three-clothoid G² path and fixed-ratio fallback
- `src/g2_upstream.rs`: upstream midpoint-parameterized three-arc solver
- `src/g2_alternatives.rs`: upstream two-arc and clothoid–line–clothoid G² fitting
- `src/composite.rs`: continuity-validated clothoid lists
- `src/spline.rs`: global waypoint-interpolating G² splines
- `src/spline/variational.rs`: upstream P4–P9 constrained spline objectives
- `src/arc_length.rs`: shared evaluation interface
- `src/geometry.rs`: transformations, trimming and bounds
- `src/offset.rs`: regular and cusp-aware parallel curves
- `src/projection.rs`, `src/projection_windows.rs`: point projection
- `src/intersection.rs`, `src/bounding_triangle.rs`: curve intersection
- `src/biarc.rs`: balanced biarcs and biarc splines
- `src/dubins.rs`: two-point and three-point Dubins paths
- `src/polyline.rs`: piecewise-linear geometry and curve approximation
- `src/aabb.rs`: immutable spatial hierarchy and query traversal
- `tests/`: public-API numerical regression tests

## Phase 2 — Numerical foundations and robust G¹ fitting

- [x] Implement specialized generalized Fresnel integrals with small-parameter,
  moderate-parameter and asymptotic regimes.
- [x] Add independent high-precision reference fixtures, documented numerical
  range and regression tests across numerical regimes.
- [x] Extend robustness tests across selected extreme scales (10⁻¹⁴⁰ to 10¹⁴⁰), subnormal curvature rates, and very large initial headings.
- [x] Improve root selection and convergence of G¹ fitting near angle branch
  boundaries, and document winding assumptions.
- [x] Create a reproducible upstream comparison harness. Pin an upstream
  revision and generate reference input/output fixtures covering ordinary
  and adversarial geometries.
- [x] Establish initial accuracy and runtime baselines.
- [x] Optimize moderate and stationary-phase evaluation using independent canonical polynomial primitives; tighten quadrature dispatch and validate 934 additional reference cases.

Keep the core native Rust. Any upstream C++ dependency for generating
fixtures should be optional and testing-only.

## Phase 3 — Composite and higher-continuity curves

- [x] Shared arc-length curve interface.
- [x] Composite clothoid curves with cumulative arc-length indexing and continuity validation.
- [x] Balanced biarcs and initial G¹ biarc spline interpolation.
- [x] Remaining core constructors: forward clothoid, two-point line, circle and three-point biarc fits, and G¹ waypoint lists.
- [x] Dubins six-family shortest path and three-point heading search.
- [x] Polyline construction, approximation, transformations and geometric queries.
- [x] Inventory all nine upstream curve types and common operations in the [parity audit](docs/upstream-parity.md).
- [x] Expose analytic position, heading, tangent, normal and ISO derivatives, curvature and heading diagnostics, and second-order G¹ fit sensitivities.
- [x] Prescribed endpoint-state and curvature boundary interpolation, quasi-G² smoothing, restricted range queries and explicit closed-domain behavior.
- [x] Complete practical method-level parity: range-angle and ellipse Dubins, curvature-profile construction, append, node extraction, adaptive sampling and both upstream text formats.
- [x] Document deliberately unreplicated C++-specific interfaces and alternate method switches in the parity audit.
- [x] Implement the published open variational biarc-spline P1–P3 objectives.
- [x] Extend variational biarcs to periodic tangent constraints.
- [x] Initial three-clothoid G² Hermite interpolation and global arc-length sampling.
- [x] Broaden G² convergence testing with known-source geometry and scale regressions.
- [ ] Consider additional path length and shape-selection optimization after v0.1.0.
- [x] Port two-arc and clothoid-line-clothoid G² alternatives.
- [x] Port the upstream three-arc parameterization, automatic angle controls and fixed outer-length solver.
- [x] Multi-point curvature-continuous splines (natural, clamped P1-type and periodic P2-type).
- [x] Prescribed waypoint G² states and Hermite fallback.
- [x] Compare P1/P2 and P4–P9 splines against pinned upstream.
- [x] Port all upstream P4–P9 variational clothoid-spline objectives.
- [x] Transformations, trimming, splitting and regular offsets.
- [x] Cusp, collapsed-arc and continuous tangent-reversal handling for nonregular offsets.
  Disconnected offset corners are rejected rather than joined by an arbitrary connector.

## Phase 4 — Geometric queries

- [x] Bounding boxes, including interior extrema.
- [x] Initial point projection and nearest-point distance with bounded search.
- [x] Initial isolated curve/curve intersections, with broad-phase pruning.
- [x] Upstream geometry and biarc comparison fixtures.
- [x] Port the upstream specialized base-curve projection and tangent-triangle intersection algorithms.
- [x] Port regular ISO offset projection and intersection variants, including composite offsets.
- [x] Extend offset queries to cusps and collapsed segments.
- [x] Boolean collision predicates for base and offset curves including overlaps.
- [x] Lazily cached, balanced AABB hierarchy for large composite curves.
- [x] Best-first projection and dual-tree intersection pruning, with performance benchmarks.
- [x] Subarc-level AABB indexing for individual curve intersections.
- [ ] Consider caching subarc indices for repeated queries after upstream feature parity.

## Phase 5 — Release preparation

- [x] Extend the pinned C++ comparison benchmarks to clamped splines and
  warm composite queries; optimize measured scalar and query bottlenecks.
- [x] Document units, conventions, tolerance policy and known limits in the
  [release guide](docs/release.md).
- [x] Verify Rust 1.88 and stable locally; configure Linux, macOS and Windows CI.
- [x] Review licensing, source attribution, crate metadata and package contents.
- [ ] Confirm final cross-platform CI and publish the initial crate release.
- [ ] Consider optional interoperability with established Rust geometry crates
  only after the dependency-free core is stable.

## Original research

Please cite Bertolazzi and Frego’s [original papers](docs/credits.md)
when using this port, especially their [G¹ fitting](https://doi.org/10.1002/mma.3114),
[G² Hermite fitting](https://doi.org/10.1016/j.cam.2018.03.029) and
[clothoid spline interpolation](https://doi.org/10.1002/mma.4700) papers.
