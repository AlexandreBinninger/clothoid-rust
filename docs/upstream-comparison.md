# Comparison against upstream Clothoids

This Rust port owes its existence to the original Clothoids library by
**Enrico Bertolazzi and Marco Frego**, whose algorithms, research and
reference implementation we gratefully acknowledge. The purpose of this
comparison is to establish mathematical compatibility and document port
behavior, not to diminish the original authors' scientific contributions.

The optional C++ test adapter compiles and calls the actual upstream
[ebertolazzi/Clothoids](https://github.com/ebertolazzi/Clothoids) library at
revision [dafdc29acee5c4f25e777c6cffe56ecb39b0ec11](https://github.com/ebertolazzi/Clothoids/tree/dafdc29acee5c4f25e777c6cffe56ecb39b0ec11)
with its pinned recursive submodules. No C++ implementation is linked
into the Rust crate, and the normal Rust test suite needs no C++ compiler
or network access.

## Reproduce the comparison

The build script is a Bash/CMake workflow tested on macOS with AppleClang.
It expects the upstream checkout and its pinned submodules, not a vendored
copy inside the Rust project:

```sh
git clone https://github.com/ebertolazzi/Clothoids.git /tmp/clothoid-upstream
git -C /tmp/clothoid-upstream checkout dafdc29acee5c4f25e777c6cffe56ecb39b0ec11
git -C /tmp/clothoid-upstream submodule update --init --recursive
bash scripts/upstream/build.sh /tmp/clothoid-upstream /tmp/clothoid-upstream-build
python3 scripts/upstream/generate.py /tmp/clothoid-upstream-build/reference
python3 scripts/upstream/generate_splines.py /tmp/clothoid-upstream-build/reference
python3 scripts/upstream/generate_geometry.py /tmp/clothoid-upstream-build/reference
cargo test --test upstream -- --nocapture
```

The optional build uses the upstream CMake static targets. Depending on
the host, upstream's third-party setup may require its documented build
prerequisites (including Ruby/Rake). The pinned checkout has the
necessary third-party headers; on the tested machine a Ruby setup warning
did not prevent the static build.

The generated files in `tests/data/upstream_*.csv` freeze the numerical
outputs for offline regression tests. The adapter source is in
`scripts/upstream/reference.cc`.

## Numerical results

### Fresnel integrals

The same 418 cases are evaluated by Rust, the upstream scalar and
three-moment overloads, and an independent 100-decimal-digit mpmath
reference. Errors are complex absolute magnitudes. The ordinary subset
(175 cases) has $\lvert a\rvert,\lvert b\rvert\le100$.

| Metric | Rust | Pinned C++ |
| --- | ---: | ---: |
| Worst absolute error, ordinary subset (all moments) | $4.44\times 10^{-16}$ | $2.09\times 10^{-10}$ |
| Worst absolute error, full grid (all moments, finite outputs) | $9.65\times 10^{-16}$ | $1.82\times 10^{41}$ |
| Non-finite or failed outputs, full grid | 0/418 | 17/418 |

The upstream scalar overload had a much smaller worst absolute error
($5.63\times 10^{-14}$ ordinary, $1.25\times 10^{-8}$ on the full grid) than its moment overload.
The very large moment errors and failed outputs occur on stress inputs,
including large linear phase and nearly linear nonstationary cases.
These are results for this pinned revision and test corpus, not a
statement about all versions or expected upstream operating ranges.

The independent high-precision reference, rather than C++ output, is
the authority when the implementations disagree.

### G¹ Hermite fitting

- 293/293 Rust fits satisfy their endpoint constraints.
- 225 cases on the same angle branch agree with C++ parameters; the
  largest normalized length difference is $1.56\times 10^{-14}$.
- 68 seam or exact-angle-tie cases are checked for endpoint validity,
  not identical parameters, because the branch policy deliberately differs.
- 2 upstream builds report success but miss the endpoint (opposing
  representations $+\pi$ and $-\pi$ of the same backward tangent).
- The worst Rust normalized endpoint error is $5.07\times 10^{-14}$.
- An additional Rust-only $65\times65$ angle grid (4,225 cases) covers the
  complete angle range, including the seam.

### G² Hermite fitting

- All 82 reference inputs fit successfully in both implementations.
- The worst Rust normalized endpoint error is $4.90\times 10^{-13}$. All joins
  share exactly the same stored position, heading and curvature.
- Upstream's worst normalized join residual is $4.05\times 10^{-11}$ across
  position, heading and curvature in these cases.
- Shapes are not expected to be equal. The maximum observed Rust/C++
  length ratio is approximately 1.465. Further optimization of G²
  length and shape is a potential improvement.

### Multi-point G² splines

The Rust port solves a global one-clothoid-per-interval system with
clamped (P1-type) or periodic (P2-type) boundary conditions, building
on Bertolazzi and Frego's 2018 spline paper. The adapter directly
calls upstream `ClothoidSplineG2::build_P1` and `build_P2` at the
pinned revision. All 12 clamped and periodic test cases converge to
matching single-arc splines; lengths agreed to approximately $2\times 10^{-15}$
relative and the largest tangent discrepancy was approximately
$3.3\times 10^{-14}$ radians on the tested machine. The natural boundary
condition and explicit-state Hermite fallback are separately tested
in Rust.

### Geometry and biarcs

The pinned C++ adapter also provides 24 bounding-box/projection/offset
cases, 81 balanced-biarc cases, and four isolated-intersection cases.
All corresponding Rust comparison tests pass:

- Projection distance differences ≤ $8.89\times 10^{-16}$ on the tested cases.
- ISO offset position differences ≤ $2.13\times 10^{-15}$.
- Rust analytic boxes are contained in the upstream conservative boxes
  within rounding tolerance (largest side gap approximately 0.00752).
- Balanced biarc lengths and curvatures agree within $4.45\times 10^{-16}$.
- Intersection parameters agree within $2.77\times 10^{-13}$.

These results are specific to the frozen comparison corpus. The Rust
query algorithms are initial independent adaptations and do not yet
claim full upstream hard-case or performance parity.

## Performance comparison

After building the test adapter, run:

```sh
/tmp/clothoid-upstream-build/reference --bench
cargo bench --bench evaluation
```

These are local release-mode measurements (median of five batches) using
the same input geometries. Upstream's CMake release flags used -Os; the
adapter used -O2, and Rust used Cargo's default optimized bench profile.
These are indicative timings, not a controlled compiler-level comparison.

| Operation | Pinned C++ | Rust |
| --- | ---: | ---: |
| Near-straight position | 1,733 ns | 26 ns |
| Moderate position | 77 ns | 176 ns |
| Oscillatory position, no stationary point | 69 ns | 78 ns |
| Oscillatory position, stationary point | 85 ns | 119 ns |
| G¹ fitting | 574 ns | 568 ns |
| G² fitting | 3,354 ns | 3,036 ns |

Rust additionally validates inputs and verifies the fitted endpoint
before returning success. The G² solvers use different parameterizations
and may produce different paths. The moderate-phase evaluator is still
slower than upstream on this example, making it a candidate for further
optimization rather than an area where performance parity is claimed.

For large composite curves, see the separate [AABB spatial benchmarks](spatial.md),
which compare the Rust hierarchy against a cached linear broad phase.

## Please cite the original authors

For work using this port, please cite the original papers by Enrico
Bertolazzi, Marco Frego and their coauthors, in particular
[G¹ fitting with clothoids](https://doi.org/10.1002/mma.3114),
[G² Hermite interpolation](https://doi.org/10.1016/j.cam.2018.03.029), and
[Interpolating clothoid splines with curvature continuity](https://doi.org/10.1002/mma.4700).
See [credits.md](credits.md) for the full original research list.
