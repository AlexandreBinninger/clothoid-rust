<p align="center">
  <img src="docs/assets/clothoid-logo.svg" alt="Ferris holding a teal Euler spiral" width="360">
</p>

<h1 align="center">clothoid-rust</h1>

<p align="center">
  <strong>Native Rust port of <a href="https://github.com/ebertolazzi/Clothoids">Clothoids</a></strong><br>
  The original C++ library and mathematical research by <strong>Enrico Bertolazzi</strong> and <strong>Marco Frego</strong>.
</p>

<p align="center">
  <a href="https://github.com/AlexandreBinninger/clothoid-rust/actions/workflows/ci.yml"><img src="https://github.com/AlexandreBinninger/clothoid-rust/actions/workflows/ci.yml/badge.svg" alt="Rust CI"></a>
  <img src="https://img.shields.io/badge/Rust-1.88%2B-f74c00?logo=rust&amp;logoColor=white" alt="Rust 1.88 or later">
  <a href="https://crates.io/crates/clothoid-rust"><img src="https://img.shields.io/crates/v/clothoid-rust" alt="crates.io"></a>
  <a href="https://pypi.org/project/clothoid-rust/"><img src="https://img.shields.io/pypi/v/clothoid-rust" alt="PyPI"></a>
  <a href="https://www.npmjs.com/package/clothoid-rust"><img src="https://img.shields.io/npm/v/clothoid-rust" alt="npm"></a>
  <img src="https://img.shields.io/badge/dependencies-none-148d87" alt="No external dependencies">
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-BSD--2--Clause-465d65" alt="BSD 2-Clause license"></a>
</p>

<p align="center">
  <a href="https://alexandrebinninger.github.io/clothoid-rust/">Interactive playground</a> ·
  <a href="#quick-start">Quick start</a> ·
  <a href="#features">Features</a> ·
  <a href="#examples">Examples</a> ·
  <a href="#documentation">Documentation</a> ·
  <a href="#please-cite-the-original-research">Citations</a>
</p>

---

A safe, dependency-free, native Rust port of the original **Clothoids**
library for planar Euler spirals, Hermite interpolation, curvature-continuous
splines and geometric queries.

The original authors deserve the primary scientific credit for the
formulations, algorithms and reference implementation on which this port
is based. We gratefully acknowledge their work. This is an independent
port pursuing progressive mathematical and functional parity, rather than
a C++ wrapper or an official distribution.

[Original repository][upstream] · [Original documentation][upstream-docs] · [Full acknowledgements and papers](docs/credits.md)

## Try it in your browser

**[Open the interactive clothoid playground ↗](https://alexandrebinninger.github.io/clothoid-rust/)**

No installation is needed. The same Rust library is compiled to
WebAssembly and performs every geometric calculation in your browser.

- **Euler spiral:** change initial curvature, curvature rate and length;
  inspect the tangent, normal and parallel offset.
- **Endpoint fitting:** drag the endpoints and change their tangent
  directions to fit a G¹ clothoid.
- **Smooth spline:** move waypoints and compare natural, clamped and
  periodic G² boundary conditions.
- **Closest point:** drag the query point and see the nearest location,
  distance and signed lateral coordinate.

Each example displays the curve, its curvature graph and equivalent
Rust code. The [playground guide](docs/playground.md) explains what to
look for and how to run it locally.

## What is a clothoid?

A clothoid, also known as an *Euler spiral*, is an arc-length-parameterized
curve whose curvature changes linearly with distance along the curve.

![A two-sided Euler spiral showing negative and positive curvature, with a graph of curvature increasing linearly through zero](docs/assets/euler-spiral.svg)

The defining equations, for arc length $s \in [0,L]$, are

$$
\begin{aligned}
\kappa(s) &= \kappa_0 + \kappa' s, \\
\theta(s) &= \theta_0 + \kappa_0 s + \frac{\kappa'}{2}s^2, \\
\mathbf{r}(s) &= \mathbf{r}_0 + \int_0^s
\begin{pmatrix}
\cos\theta(t)\\
\sin\theta(t)
\end{pmatrix}\,\mathrm{d}t.
\end{aligned}
$$

The nice part: changing $\kappa_0$ and $\kappa'$ gives you three curve
families with a single Rust type.

| Parameters | Curve |
| --- | --- |
| $\kappa_0 = \kappa' = 0$ | Straight segment |
| $\kappa' = 0,\quad \kappa_0 \ne 0$ | Circular arc |
| $\kappa' \ne 0$ | Clothoid |

$G^1$ interpolation matches positions and tangent directions; $G^2$
also matches curvature. Clothoid splines can therefore join curves
smoothly without abrupt curvature changes.

## Quick start

Requires **Rust 1.88 or later**. No C++, CMake, Python or MATLAB is
required to use the library.

Install the published crate from [crates.io](https://crates.io/crates/clothoid-rust):

```sh
cargo add clothoid-rust
```

Or add the development version from GitHub to your `Cargo.toml`:

```toml
[dependencies]
clothoid-rust = { git = "https://github.com/AlexandreBinninger/clothoid-rust.git" }
```

Or use `path = "../clothoid-rust"` for a local checkout. The library is
imported as `clothoid`.

```rust
use clothoid::{Clothoid, Pose};

fn main() -> Result<(), clothoid::Error> {
    // Initial curvature 0, curvature rate 0.1, arc length 5.
    let curve = Clothoid::new(Pose::new(0.0, 0.0, 0.0), 0.0, 0.1, 5.0)?;

    let midpoint = curve.sample(2.5)?;
    let endpoint = curve.end()?;

    println!("{midpoint:?}");
    println!("{endpoint:?}");
    Ok(())
}
```

## Other languages

The same Rust core is exposed through lightweight bindings (initial releases
cover common geometry, not every Rust API):

- **Python:** `pip install clothoid-rust` · [PyPI](https://pypi.org/project/clothoid-rust/) · [Python guide and NumPy plotting examples](bindings/python/README.md).
- **JavaScript / TypeScript:** `npm install clothoid-rust` · [npm](https://www.npmjs.com/package/clothoid-rust) · [Browser and Node.js WebAssembly guide](bindings/javascript/README.md).

See the [binding build and release guide](docs/bindings.md) for installation,
local development and registry publication.

## Features

![Real examples generated by the Rust library: G1 fitting, a G2 spline through waypoints, and geometric queries showing a bounding box, offset and closest-point projection](docs/assets/curve-examples.svg)

| Area | Implemented capabilities |
| --- | --- |
| **Curve primitives** | Clothoid, straight segment, circle arc, biarc, polyline; position, heading, curvature, tangent and normal |
| **Differential geometry** | Analytic position and ISO offset derivatives, heading/curvature extrema and variation, bending/jerk/snap energy, G¹ fit gradients and Hessians |
| **Numerical foundation** | Generalized Fresnel integrals and their first two weighted moments; stable small-phase, canonical polynomial, quadrature and asymptotic regimes |
| **Hermite fitting** | $G^1$ single-clothoid and forward fitting; line, circle and three-point biarc constructors; $G^2$ two-arc, three-arc (automatic or fixed outer lengths) and clothoid–line–clothoid fitting |
| **Splines** | Multi-point $G^1$ clothoid lists; $G^2$ natural, clamped, prescribed-curvature, periodic and variational P4–P9 splines; prescribed endpoint and waypoint states; quasi-G² smoothing; local and open/periodic variational P1–P3 $G^1$ biarc splines |
| **Bounded-curvature paths** | Two-point Dubins (six families), range angles and sampled/refined/ellipse three-point Dubins |
| **Composite curves** | Shared arc-length trait, validated $G^0$, $G^1$ and $G^2$ joins, binary-search segment lookup, curvature profiles, append, node data, text tables, reversal and cached AABB indexing |
| **Geometry** | Translation, rotation, scaling, trimming, splitting, tight bounding boxes, regular and cusp-aware ISO offsets, adaptive sampling and tolerance-based polyline approximation |
| **Queries** | Upstream-style closest-point projection and tangent-triangle intersections on base curves and regular or singular ISO offsets, with AABB acceleration; restricted-range, normal coordinates, closed-domain queries and boolean collision |

The native core of **v0.1.0** represents all nine upstream curve
families. It is an independent initial release, not a promise of exact
C++ API compatibility or global numerical convergence.
See the [parity audit](docs/upstream-parity.md),
[numerical conventions and limitations](docs/release.md), and
[development roadmap](ROADMAP.md).

## Examples

### G¹ Hermite interpolation

Fit a single clothoid between two endpoint poses:

```rust
use clothoid::{Clothoid, Pose};

let curve = Clothoid::fit_g1(
    Pose::new(0.0, 0.0, 0.0),
    Pose::new(4.0, 2.0, 0.8),
).unwrap();
```

### G² Hermite interpolation

Use `fit_g2` for three clothoids, `fit_g2_two_arc` for two clothoids,
or `fit_g2_clc` for a clothoid, straight line and clothoid. All
match position, tangent and curvature at both endpoints.
Use `fit_g2_fixed_lengths` to prescribe the first and last arc
lengths, or `fit_g2_with_angle_limits` for upstream's automatic
outer-length heuristic with configurable angle controls.
The two-arc and CLC families have more restrictive existence conditions;
see the [illustrated interpolation guide](docs/interpolation.md).

### Curvature-continuous splines

The multi-point solver follows the formulation of Bertolazzi and Frego,
globally solving the waypoint tangent directions to enforce curvature
continuity.

```rust
use clothoid::{ClothoidSpline, Point};

let points = [
    Point::new(0.0, 0.0),
    Point::new(1.0, 0.5),
    Point::new(2.5, 1.2),
    Point::new(4.0, 0.3),
];
let spline = ClothoidSpline::interpolate(&points).unwrap();
let midpoint = spline.sample(spline.length() / 2.0).unwrap();
```

Clamped endpoint headings, periodic closure and explicit tangent/curvature
states are also supported. To select a variational objective:

```rust
use clothoid::SplineObjective;

let optimized = ClothoidSpline::interpolate_optimized(
    &points, SplineObjective::BendingEnergy,
).unwrap();
```

All six original P4–P9 objectives are available; see the
[illustrated spline guide](docs/splines.md), including
[before/after quasi-G² smoothing](docs/assets/quasi-g2-smoothing.svg).

### Geometric operations

```rust
use clothoid::{Clothoid, Point, Pose};

let curve = Clothoid::new(Pose::new(0.0, 0.0, 0.1), -0.2, 0.15, 6.0).unwrap();

let bounds = curve.bounding_box().unwrap();
let closest = curve.project(Point::new(2.0, 1.0)).unwrap();
let offset = curve.offset(0.2).unwrap();
let offset_closest = offset.project(Point::new(2.0, 1.0)).unwrap();
let base_s = offset.base_parameter(offset_closest.s).unwrap();
let (left, right) = curve.split_at(3.0).unwrap();
```

For offsets that may reverse at a cusp or collapse to a point,
use `offset_with_cusps` and inspect `singular_parameters()`:

```rust
let base = Clothoid::new(Pose::default(), 0.0, 1.0, 2.0).unwrap();
let parallel = base.offset_with_cusps(1.0).unwrap();
assert_eq!(parallel.singular_parameters(), &[0.5]);
```

![A cusp, its signed speed, and a circular offset collapsed to its center](docs/assets/singular-offsets.svg)


### Run the examples

From a checkout of this repository:

```sh
cargo run --example fit_g1
cargo run --example fit_g2
cargo run --example fit_g2_alternatives
cargo run --example fit_spline
cargo run --example fit_spline_optimized
cargo run --example fit_biarc_optimized
cargo run --example geometry_operations
cargo run --example path_families
cargo run --example fit_constructors
cargo run --example spatial_queries
```

The interpolation examples export sampled curves as CSV.

### Variational biarc splines

Optimize the tangent directions of a $G^1$ spline using the three
objectives from the original authors' [2021 biarc spline paper](https://doi.org/10.14733/cadaps.2021.66-85).

![Three optimized biarc splines through the same waypoints, with their piecewise-constant curvature profiles](docs/assets/biarc-optimization.svg)

```rust
use clothoid::{BiarcObjective, BiarcSpline, Point};

let points = [
    Point::new(0.0, 0.0),
    Point::new(1.0, 0.3),
    Point::new(2.0, 1.2),
    Point::new(3.0, 0.2),
];
let spline = BiarcSpline::interpolate_optimized(
    &points, BiarcObjective::BendingEnergy,
).unwrap();
```

For a closed curve, use `BiarcSpline::interpolate_periodic(&points, objective)`
with the same three objectives. The endpoint tangent is shared, including
the correct angular winding.

See [biarc geometry and optimization](docs/geometry.md#biarcs-and-biarc-splines).
The optimizer is an adaptation of the paper, rather than a direct
port of a C++ optimizer in the pinned library.

### Dubins paths and polylines

![Two-point and three-point Dubins curves, plus a polyline approximation](docs/assets/path-families.svg)

Use the two-point `Dubins::fit` or three-point `Dubins3p::fit`
solver for curves constrained by a maximum absolute curvature.
`PolyLine` constructs piecewise-linear geometry from points or
approximates a smooth curve to a spatial tolerance. See
[path families](docs/path-families.md) for the mathematical formulation
and original research.

### Additional curve constructors

![Forward clothoid, three-point circle and biarc, and a G1 waypoint list](docs/assets/additional-constructors.svg)

The upstream line and circle constructors, three-point biarc fitting,
forward clothoid fitting with prescribed initial curvature, and
$G^1$ waypoint lists are now available. See
[additional constructors](docs/interpolation.md#additional-curve-constructors)
for the formulas and examples.

## Numerical accuracy

The Rust port is tested against both independent high-precision references
and a pinned build of the original C++ library. The comparison harness is
optional; everyday Rust tests run offline without C++.

| Validation corpus | Cases |
| --- | ---: |
| 100-decimal-digit Fresnel references | 1,352 (418 + 934 fast-path and boundary cases) |
| G¹ / G² three-arc upstream fits | 293 / 82 |
| G² fixed-length / angle-control fit attempts | 29 / 21 |
| G² two-arc / CLC upstream fit attempts | 90 / 90 |
| P1/P2 upstream spline comparisons | 12 |
| P4–P9 variational spline comparisons | 36 |
| Endpoint states, smoothing and restricted-list queries | 22 |
| Range angles, ellipse Dubins and curvature-profile node data | 59 |
| Geometry, biarcs and intersection comparisons | 165 |
| Optimized biarc fixed-heading geometry comparisons | 30 |
| Regular offset projection and intersection comparisons | 48 |
| Singular offset projection and intersection comparisons | 21 |
| Dubins / three-point Dubins / polyline comparisons | 83 / 16 / 9 |
| Circle constructors / three-point biarcs / G¹ lists | 34 / 45 / 5 |
| Independent forward-fitting endpoints | 21 |
| Differential geometry / G¹ fit sensitivity comparisons | 48 / 21 |

See [numerical methods](docs/numerics.md) and the
[upstream comparison report](docs/upstream-comparison.md) for measured
accuracy, benchmarks, reproducibility and known limitations. The supported
generalized Fresnel input domain is finite coefficients with
$\lvert a\rvert \le 2\times10^{15}$ and $\lvert b\rvert \le 10^{15}$,
with phase convention $\frac{a}{2}t^2+bt+c$.

The release candidate includes a faster canonical Fresnel evaluator
and optimized query refinement. See the [benchmark comparison](docs/upstream-comparison.md#performance-comparison)
for local timings against both the previous Rust version and the
pinned C++ implementation, including workloads where upstream remains
faster.

## Documentation

| Guide | Contents |
| --- | --- |
| [Interactive playground](docs/playground.md) | Beginner-friendly browser examples and local build instructions |
| [Numerical methods](docs/numerics.md) | Generalized Fresnel integrals, precision and performance |
| [Hermite interpolation](docs/interpolation.md) | G¹ and G² formulations and solver details |
| [Composite curves and splines](docs/splines.md) | Global indexing, natural/clamped/periodic splines |
| [Differential geometry](docs/differential.md) | Derivatives, curvature variation and energies, fit sensitivities |
| [Feature-parity audit](docs/upstream-parity.md) | Nine upstream curve families, capability inventory and remaining work |
| [Dubins and polylines](docs/path-families.md) | Bounded-curvature paths and tolerance-based approximation |
| [Geometric operations](docs/geometry.md) | Transformations, bounds, offsets, projections, intersections and biarcs |
| [Spatial hierarchy](docs/spatial.md) | Lazy AABB indexing, accelerated queries and large-spline benchmarks |
| [Upstream comparison](docs/upstream-comparison.md) | Pinned C++ reference, results and benchmarks |
| [Release preparation](docs/release.md) | Numerical conventions, supported domain, test and packaging procedure |
| [Changelog](CHANGELOG.md) | Initial release scope |
| [Roadmap](ROADMAP.md) | Future port priorities |
| [Credits and bibliography](docs/credits.md) | Original authors and scientific publications |

Generate and open the Rust API documentation locally:
```sh
cargo doc --open
```

### Development

```sh
cargo fmt --all -- --check
cargo clippy --all-targets -- -D warnings
cargo test --all-targets
cargo test --doc
cargo bench --bench evaluation
cargo bench --bench spatial
```

The vector diagrams in the README and technical guides are generated
directly from the Rust implementation.
To regenerate them, run `cargo run --example generate_readme_assets`.

---

## Original authors and acknowledgements

We gratefully acknowledge the creators and contributors of the
original Clothoids library:

- **Enrico Bertolazzi** — lead developer and coauthor of the foundational
  mathematical research.
- **Marco Frego** — coauthor of the foundational research, mathematical
  development, Fresnel integral evaluation and Dubins algorithms.
- **Francesco Biral** — upstream testing and research on biarc splines.
- **Paolo Bevilacqua** — upstream development and curve-intersection research.
- **Sebastiano Taddei** — upstream Python support and bug reporting.
- **Mattia Piazza** — upstream contributions and research on three-point Dubins optimization.

Their work is the foundation of this port. Please visit the
[original library][upstream] and [its documentation][upstream-docs]
for the original algorithms, their scientific publications and
additional contributor acknowledgements.

## License

This port and the original Clothoids library both use BSD 2-Clause.
The Rust code is licensed under [LICENSE](LICENSE); the
[upstream license and original copyright notice](LICENSE-UPSTREAM)
are also reproduced for attribution. Any direct translations of upstream
source retain the original copyright and license conditions.

The logo features Ferris, created by **Karen Rustad Tölva** and released
under CC0; see the [artwork credits](docs/assets/README.md) and
[rustacean.net](https://rustacean.net/).

## Please cite the original research

**If you use this port, please cite the papers by Enrico Bertolazzi,
Marco Frego and their coauthors relevant to your work.** Their research
is the foundation of this library, and citation should acknowledge their
original contributions. We do not ask you to cite this Rust port.

The first three papers cover the core functionality implemented here:

- Enrico Bertolazzi and Marco Frego, [G¹ fitting with clothoids](https://doi.org/10.1002/mma.3114), 2015.
  ([Open preprint](https://arxiv.org/abs/1305.6644))
- Enrico Bertolazzi and Marco Frego, [On the G² Hermite interpolation problem with clothoids](https://doi.org/10.1016/j.cam.2018.03.029), 2018.
- Enrico Bertolazzi and Marco Frego, [Interpolating clothoid splines with curvature continuity](https://doi.org/10.1002/mma.4700), 2018.

Related original Clothoids research:

- Enrico Bertolazzi and Marco Frego, [A Note on Robust Biarc Computation](https://doi.org/10.14733/cadaps.2019.822-835), 2019.
- Marco Frego and Enrico Bertolazzi, [Point-Clothoid Distance and Projection Computation](https://doi.org/10.1137/18M1200439), 2019.
- Enrico Bertolazzi, Paolo Bevilacqua and Marco Frego, [Efficient intersection between splines of clothoids](https://doi.org/10.1016/j.matcom.2019.10.001), 2020.
- Enrico Bertolazzi, Marco Frego and Francesco Biral, [Interpolating Splines of Biarcs from a Sequence of Planar Points](https://doi.org/10.14733/cadaps.2021.66-85), 2021 (published online in 2020).
- Mattia Piazza, Enrico Bertolazzi and Marco Frego, [A Non-Smooth Numerical Optimization Approach to the Three-Point Dubins Problem (3PDP)](https://doi.org/10.3390/a17080350), 2024.
- L. E. Dubins, [On Curves of Minimal Length with a Constraint on Average Curvature, and with Prescribed Initial and Terminal Positions and Tangents](https://doi.org/10.2307/2372560), 1957.
- Marco Frego, [Closed form parametrisation of 3D clothoids by arclength with both linear varying curvature and torsion](https://doi.org/10.1016/j.amc.2021.126907), 2022.

For complete publication details, see [Acknowledgements and citations](docs/credits.md)
or download the [BibTeX bibliography](CITATION.bib).

[upstream]: https://github.com/ebertolazzi/Clothoids
[upstream-docs]: https://ebertolazzi.github.io/Clothoids/
