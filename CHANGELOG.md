# Changelog

## 0.1.0 — initial release candidate (unpublished)

A dependency-free BSD-2-Clause native Rust **port** of the original
[Clothoids](https://github.com/ebertolazzi/Clothoids) library and the
research of **Enrico Bertolazzi and Marco Frego**.

- All nine upstream curve families represented: line, circle, clothoid,
  biarc, biarc list, clothoid list, Dubins, three-point Dubins, polyline.
- Generalized Fresnel integrals and analytic moments, G¹ and G² Hermite
  fitting, forward interpolation, optimized splines and quasi-G² smoothing.
- Differential geometry, curvature diagnostics, analytic G¹ sensitivities,
  transformations, cusp-aware ISO offsets, and adaptive sampling.
- Triangle-based intersection and point projection, cached composite
  AABB indices, restricted ranges, normal coordinates, boolean collisions,
  and closed-domain handling.
- Curvature-profile integration, node data, checked incremental lists,
  and both upstream list text formats.
- High-precision Fresnel references, pinned C++ comparison corpora,
  scale-invariance and degenerate-case regressions, reproducible benchmarks.
- Browser playground built from the same Rust crate via WebAssembly, with interactive examples and copyable Rust snippets.
- Rust 1.88 minimum supported version; no unsafe code or third-party
  Rust dependencies.

See the [feature-parity audit](docs/upstream-parity.md) for deliberate
differences from the C++ interface, and the [release guide](docs/release.md)
for conventions and limitations.

Please cite the [original research and authors](docs/credits.md)
when using the port; their formulations and implementation are its
scientific foundation.
