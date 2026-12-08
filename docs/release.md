# Release: conventions, validation and packaging

This is the independent native Rust **port** of the original
[Clothoids](https://github.com/ebertolazzi/Clothoids) project by
**Enrico Bertolazzi and Marco Frego**, under BSD-2-Clause. The upstream
library and research remain the scientific reference. The initial
release is `0.1.0`; it is not an official distribution
or a drop-in C++ API replacement. See the
[feature-parity audit](upstream-parity.md) for deliberate scope decisions.

## Numerical conventions

- Coordinates and arc lengths use the caller's consistent length unit.
  For a scale factor $f>0$, curvature scales as $1/f$ and curvature rate
  as $1/f^2$. Headings and angles are in radians.
- Positive curvature is a counterclockwise turn; positive ISO offset
  is left of the base tangent. SAE is obtained by negating the offset.
  Base and offset arc lengths are distinct, with explicit conversion APIs.
- Primitive sampling accepts $s\in[0,L]$. Composite sampling uses the
  preceding segment at an exact join, while `nodes` returns the following
  segment's state. Closed wrapping is explicit.
- The generalized Fresnel phase is $at^2/2+bt+c$ with finite inputs
  $|a|\le 2\times10^{15}$, $|b|\le10^{15}$. The oscillatory
  evaluation uses compensated phase reduction; the absolute error
  target is more meaningful than relative error near a zero integral.
- Unwrapped headings are binary64 values. For extremely large headings,
  small turns may not be representable as unwrapped numbers. Geometric
  derivatives use compensated tangent directions; trimming, rotation
  and reversal can return an equivalent reduced heading to preserve
  the locus.
- Geometric query tolerances are *absolute spatial distances* and
  include floating-point rounding allowances. Defaults scale with
  curve length. Use explicit tolerances when the application needs
  a particular spatial resolution.
- At self-intersections or multiple equally close points, a normal
  projection need not be unique. Tangential intersection parameters
  are ill-conditioned; overlap is represented explicitly by
  `NonIsolatedIntersection` (or a true boolean collision).

## Known limits

The solvers are bounded and return `Result`, rather than promising
convergence for arbitrary inputs. Finite binary64 coordinates can
still be too ill-scaled for a particular computation, especially
when a small distance is combined with a very large world origin,
or when high-order curvature powers overflow. The release includes
scale regressions across $10^{-140}$ to $10^{140}$ for selected
fitting and geometric-query cases, not a universal guarantee over
that entire range for every operation.

High-phase or near-tangential queries may exhaust their work budget.
Nonregular offsets can have cusps and collapsed arcs. Nonzero
offsets of disconnected corners require an explicit connector
convention. Endpoint text records are refit, so they cannot
represent every winding arc losslessly; use the six-column table.
The three-point Dubins optimizer and nonlinear spline solvers are
numerical methods, not global optimality certificates.

See [numerical methods](numerics.md), [geometry](geometry.md) and
[upstream comparisons](upstream-comparison.md) for details and
measured accuracy.

## Reproducible release checks

The Rust crate has no runtime dependencies and requires Rust 1.88 or
later. CI runs stable and 1.88 on Linux, macOS and Windows.

```sh
cargo +1.88.0 test --locked --all-targets
cargo +1.88.0 test --locked --doc
cargo +stable test --locked --all-targets
cargo +stable test --locked --doc
cargo +stable fmt --all -- --check
cargo +stable clippy --locked --all-targets -- -D warnings
RUSTDOCFLAGS="-D warnings" cargo +stable doc --locked --no-deps
cargo +stable bench --locked --bench evaluation --bench spatial
cargo +stable package --locked
```

The optional C++ adapter and high-precision Python generators are
development-only; the package builds and tests without either.
The archive must include `LICENSE`, `LICENSE-UPSTREAM`,
`CITATION.bib`, reference fixtures, and the documentation assets.
Cargo verifies the archive by rebuilding it.

Local stable and Rust 1.88.0 validation succeeded on x86_64 macOS.
Version 0.1.0 is available on [crates.io](https://crates.io/crates/clothoid-rust)
and as a [GitHub release](https://github.com/AlexandreBinninger/clothoid-rust/releases/tag/v0.1.0).
For later releases, confirm the final cross-platform CI run and registry
authorization. Publication and tagging remain explicit maintainer actions.
See the [binding release guide](bindings.md) for PyPI and npm.

## Scientific credit

Please cite the [original authors and their papers](credits.md),
especially the works on G¹ Hermite fitting, G² Hermite interpolation,
and curvature-continuous clothoid splines. The included
[BibTeX bibliography](../CITATION.bib) contains the original research
references. Retain the original [BSD license](../LICENSE-UPSTREAM)
when redistributing adapted upstream source.
