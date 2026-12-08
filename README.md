# clothoid-rust

**Native Rust port of [Clothoids][upstream], the original C++ library
by Enrico Bertolazzi and Marco Frego.**

This project is dedicated to bringing the original Clothoids library
and its authors' mathematical work to the Rust ecosystem. The
original authors deserve the primary scientific credit for the
clothoid algorithms, spline formulations and reference implementation
on which this port is based. We are grateful for their research and
for making the library available under a permissive license.

- [Original Clothoids repository][upstream]
- [Original Clothoids documentation][upstream-docs]
- [Acknowledgements and original papers](docs/credits.md)

This is an independent Rust port, not an official distribution or
a drop-in C++ API replacement. The goal is progressive mathematical
and functional parity with the original project, adapting algorithms
to an idiomatic, safe Rust API and validating results against both
independent references and the original C++ implementation.

## Getting started

Requires Rust 1.88 or later. The initial implementation has no external
dependencies and does not require C++, CMake, Python or MATLAB.

```sh
cargo test
cargo run --example fit_g1
cargo run --example fit_g2
cargo run --example fit_spline
cargo run --example geometry_operations
cargo doc --open
```

For local use from another Cargo project:

```toml
[dependencies]
clothoid-rust = { path = "../clothoid-rust" }
```

The library is imported as `clothoid`.

## Example

Construct a clothoid whose curvature grows from zero to 0.5 over five
units of arc length:

```rust
use clothoid::{Clothoid, Pose};

fn main() -> Result<(), clothoid::Error> {
    let curve = Clothoid::new(Pose::new(0.0, 0.0, 0.0), 0.0, 0.1, 5.0)?;
    let midpoint = curve.sample(2.5)?;
    let endpoint = curve.end()?;

    println!("{midpoint:?}");
    println!("{endpoint:?}");

    // Find a curve between two specified positions and tangent headings.
    let fitted = Clothoid::fit_g1(
        Pose::new(0.0, 0.0, 0.0),
        Pose::new(4.0, 2.0, 0.8),
    )?;

    println!("Length: {}", fitted.length());
    Ok(())
}
```

## Geometry and conventions

A clothoid is described by its starting pose (x₀, y₀, θ₀), initial curvature
κ₀, curvature rate κ′, and arc length L. At arc length s:

- κ(s) = κ₀ + κ′ s
- θ(s) = θ₀ + κ₀ s + κ′ s² / 2
- x(s) = x₀ + ∫₀ˢ cos θ(t) dt
- y(s) = y₀ + ∫₀ˢ sin θ(t) dt

Angles are in radians, positive curvature turns counterclockwise, and
evaluation is restricted to 0 ≤ s ≤ L. Negative curvature is supported.
Straight segments (κ₀ = κ′ = 0) and circular arcs (κ′ = 0) share the same
representation as general clothoids.

G¹ interpolation matches endpoint positions and tangent directions; G²
interpolation additionally matches curvature.

## Implementation status

| Capability | Status |
| --- | --- |
| Point, pose and planar clothoid representation | Implemented |
| Straight segments and circular arcs | Implemented |
| Position, heading, curvature, tangent and normal | Implemented |
| Reverse traversal | Implemented |
| Single-clothoid G¹ Hermite interpolation | Implemented, safeguarded solver |
| Specialized generalized Fresnel integrals (moments 0–2) | Implemented |
| Three-clothoid G² Hermite interpolation | Initial implementation |
| Shared arc-length evaluation interface | Implemented |
| Validated composite clothoid curves (G0/G1/G2) | Implemented |
| Multi-point G² clothoid splines (natural, clamped, periodic) | Implemented |
| Prescribed G² waypoint-state interpolation | Implemented |
| Transformations, trimming and splitting | Implemented |
| Axis-aligned bounding boxes | Implemented |
| Regular parallel offsets | Implemented |
| Closest-point projection and distance | Initial implementation |
| Isolated curve intersections | Initial implementation |
| Biarcs and G¹ biarc splines | Initial implementation |
| Additional spline optimization targets | Planned |
| Independent high-precision references and performance benchmarks | Implemented |
| Pinned upstream C++ comparison harness | Implemented |

## Generalized Fresnel integrals

The public numerical API uses the same phase convention as the upstream library:

```rust
use clothoid::fresnel::{generalized, generalized_moments};

let value = generalized(2.0, -0.5, 0.1).unwrap();
let moments = generalized_moments(2.0, -0.5, 0.1).unwrap();
```

Here `generalized(a, b, c)` returns the cosine and sine integrals of
θ(t) = a t²/2 + b t + c on [0, 1]. `generalized_moments` also returns
the integrals weighted by t and t², useful for interpolation Jacobians.

The implementation uses three numerical regimes:

- Small phase: cancellation-resistant Taylor expansion (cubic order).
- Moderate phase: bounded composite 8/12/16-point Gauss–Legendre quadrature.
- Highly oscillatory phase: asymptotic endpoint primitives and, when
  relevant, an analytical Gaussian stationary-phase contribution with
  compensated phase arithmetic.

Work is bounded independently of the number of oscillations. Lines and
circular arcs also retain their closed-form geometric evaluators.

The supported generalized integral domain is finite coefficients with
|a| ≤ 2×10¹⁵ and |b| ≤ 10¹⁵; the constant phase c may be any finite
binary64 value. Outside the supported range, an error is returned rather
than silently aliasing oscillations. Accuracy is primarily absolute;
relative error can deteriorate for integrals close to zero, and very
large geometric inputs can still exceed the representable range of
dimensional parameters or coordinates.

The G¹ solver uses damped Newton iteration and a safeguarded root
bracket fallback, including improved angle-branch handling. The initial
G² solver uses an analytic Fresnel-moment Jacobian to fit a piecewise
linear curvature profile over three clothoids. Neither guarantees
global convergence or shortest length, and specified winding numbers
are not supported. See [docs/interpolation.md](docs/interpolation.md).

## Multi-point clothoid splines

Following the seminal spline formulation of Bertolazzi and Frego,
the port globally solves for tangent directions that enforce
curvature continuity between consecutive clothoid intervals.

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

Also available: clamped endpoint headings, periodic closed splines,
explicit waypoint position/tangent/curvature constraints, and
immutable composite curves with binary-search arc-length indexing.
See [the spline documentation](docs/splines.md).

## Geometry operations

The port now supports translations, rotations, uniform scaling,
trimming, splitting, tight axis-aligned bounds, regular ISO offsets,
point projection, distance and isolated intersection queries.

```rust
use clothoid::{Clothoid, Point, Pose};

let curve = Clothoid::new(Pose::new(0., 0., 0.1), -0.2, 0.15, 6.).unwrap();
let bounds = curve.bounding_box().unwrap();
let closest = curve.project(Point::new(2., 1.)).unwrap();
let offset = curve.offset(0.2).unwrap();
```

Biarcs and G¹ biarc splines are also available. See
[geometry.md](docs/geometry.md) for conventions, algorithms, query
tolerances and numerical limitations.

## Development

```sh
cargo fmt --all -- --check
cargo clippy --all-targets -- -D warnings
cargo test --all-targets
cargo test --doc
cargo bench --bench evaluation
```

See [docs/numerics.md](docs/numerics.md) for numerical methods, measured
accuracy and benchmark results, and [ROADMAP.md](ROADMAP.md) for the
remaining port milestones. The [upstream comparison](docs/upstream-comparison.md)
includes accuracy and performance results against the pinned C++ library.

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
- **Mattia Piazza** — upstream bug reporting.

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

## Please cite the original research

**If you use this port, please cite the papers by Enrico Bertolazzi,
Marco Frego and their coauthors relevant to your work.** Their research
is the foundation of this library, and citation should acknowledge their
original contributions, not just the Rust port.

The first three papers cover the core functionality implemented here:

- Enrico Bertolazzi and Marco Frego, [G¹ fitting with clothoids](https://doi.org/10.1002/mma.3114), 2015.
  ([Open preprint](https://arxiv.org/abs/1305.6644))
- Enrico Bertolazzi and Marco Frego, [On the G² Hermite interpolation problem with clothoids](https://doi.org/10.1016/j.cam.2018.03.029), 2018.
- Enrico Bertolazzi and Marco Frego, [Interpolating clothoid splines with curvature continuity](https://doi.org/10.1002/mma.4700), 2018.

Related original Clothoids research and future port milestones:

- Enrico Bertolazzi and Marco Frego, [A Note on Robust Biarc Computation](https://doi.org/10.14733/cadaps.2019.822-835), 2019.
- Marco Frego and Enrico Bertolazzi, [Point-Clothoid Distance and Projection Computation](https://doi.org/10.1137/18M1200439), 2019.
- Enrico Bertolazzi, Paolo Bevilacqua and Marco Frego, [Efficient intersection between splines of clothoids](https://doi.org/10.1016/j.matcom.2019.10.001), 2020.
- Enrico Bertolazzi, Marco Frego and Francesco Biral, [Interpolating Splines of Biarcs from a Sequence of Planar Points](https://doi.org/10.14733/cadaps.2021.66-85), 2021 (published online in 2020).
- Marco Frego, [Closed form parametrisation of 3D clothoids by arclength with both linear varying curvature and torsion](https://doi.org/10.1016/j.amc.2021.126907), 2022.

For complete publication details, see [Acknowledgements and citations](docs/credits.md)
or download the [BibTeX bibliography](CITATION.bib).

[upstream]: https://github.com/ebertolazzi/Clothoids
[upstream-docs]: https://ebertolazzi.github.io/Clothoids/
