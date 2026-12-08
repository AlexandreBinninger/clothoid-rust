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
python3 scripts/upstream/generate_singular_offsets.py /tmp/clothoid-upstream-build/reference
python3 scripts/upstream/generate_path_families.py /tmp/clothoid-upstream-build/reference
python3 scripts/upstream/generate_constructors.py /tmp/clothoid-upstream-build/reference
python3 scripts/upstream/generate_differential.py /tmp/clothoid-upstream-build/reference
python3 scripts/upstream/generate_biarc_splines.py /tmp/clothoid-upstream-build/reference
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

### Three-arc G² Hermite fitting

The new default solver follows upstream `G2solve3arc`; the
comparison includes actual segment lengths and join curvatures, not
just endpoint constraints. The strict upstream-style Rust solver
matches all 82 ordinary upstream cases without the fixed-ratio
fallback. The optional controls and fixed-length solver are also
compared against the original.

| Metric | Automatic | Fixed lengths | Angle controls |
| --- | ---: | ---: | ---: |
| Successful upstream and Rust fits | 82 / 82 | 23 / 29 | 21 / 21 |
| Unsuccessful upstream and Rust fits | 0 | 6 | 0 |
| Worst normalized total length difference | $4.13\times10^{-11}$ | $2.52\times10^{-11}$ | $4.13\times10^{-11}$ |
| Worst normalized segment length difference | $4.13\times10^{-11}$ | $2.52\times10^{-11}$ | $4.13\times10^{-11}$ |
| Worst normalized join curvature difference | $2.92\times10^{-10}$ | $1.48\times10^{-10}$ | $1.82\times10^{-10}$ |
| Worst normalized Rust endpoint position error | $2.94\times10^{-13}$ | $1.26\times10^{-13}$ | $2.94\times10^{-13}$ |

Lengths are normalized by the chord and curvature differences are
multiplied by the chord. All Rust joins share exactly the stored
position, heading and curvature. Upstream's worst normalized join
residual on the 82 ordinary cases is $4.05\times10^{-11}$. All
successful fixed-length fits retain the exact prescribed first
and last lengths. The table describes the pinned reference corpus,
not guaranteed convergence for arbitrary geometry.

### Two-arc and clothoid–line–clothoid fitting

The adapter calls upstream `G2solve2arc` and `G2solveCLC` on 90
inputs each, including independently integrated known-feasible
constructions. Unlike three-arc fitting, these families need not
admit a solution for arbitrary endpoint states.

| Metric | Two-arc | CLC |
| --- | ---: | ---: |
| Successful upstream and Rust fits | 35 / 90 | 8 / 90 |
| Unsuccessful upstream and Rust fits | 55 / 90 | 82 / 90 |
| Worst normalized total length difference | $1.90\times10^{-13}$ | $1.18\times10^{-15}$ |
| Worst normalized segment length difference (nondegenerate splits) | $5.01\times10^{-13}$ | $2.59\times10^{-13}$ |
| Worst normalized Rust endpoint position error | $1.95\times10^{-13}$ | $4.81\times10^{-14}$ |

All successful paths satisfy the prescribed endpoint states and
validated $G^2$ joins. Segment lengths in a rank-deficient
single-clothoid solution are not unique, so the comparison
excludes such splits from the segment-length metric. These
convergence counts describe the pinned corpus rather than
proofs of existence or nonexistence for all geometries.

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

### Variational P4–P9 splines

The adapter calls `ClothoidSplineG2::build_PN` for all six
variational targets on six waypoint sets each, including straight
lines, short curves, nonuniform spacing, sinusoidal data and a
circular arc. The Rust solver uses the same objectives and
continuity constraints but a reduced two-variable optimization
instead of upstream's general Pipal NLP solver.

| Metric | Result |
| --- | ---: |
| Successful upstream and Rust fits | 36 / 36 |
| Worst scaled objective difference | $6.30\times10^{-11}$ |
| Worst relative total length difference | $1.46\times10^{-12}$ |
| Worst waypoint heading difference | $9.08\times10^{-10}$ rad |

The objective difference is measured as
$\lvert F_{\mathrm{Rust}}-F_{\mathrm{C++}}\rvert/(1+\lvert F_{\mathrm{C++}}\rvert)$,
including cases with an objective of exactly or nearly zero.
All fits use one clothoid per interval and pass the dimensional
interpolation and curvature-continuity checks. These are local
solutions compared on the pinned corpus, not a proof of global
optimality.

### Geometry and biarcs

The pinned C++ adapter also provides 64 bounding-box/projection/offset
cases (including standard and quasi-circular projection), 81 balanced-biarc
cases, and 20 isolated-intersection cases with multi-turn arcs.
All corresponding Rust comparison tests pass:

- Projection distance differences ≤ $9.33\times 10^{-15}$ on the tested cases.
- ISO offset position differences ≤ $5.12\times 10^{-15}$.
- Rust analytic boxes are contained in the upstream conservative boxes
  within rounding tolerance (largest side gap approximately 0.00752).
- Balanced biarc lengths and curvatures agree within $4.45\times 10^{-16}$.
- Intersection parameters agree within $6.06\times 10^{-10}$.

These results are specific to the frozen comparison corpus. The Rust
query algorithms now follow the upstream base-curve projection and
tangent-triangle intersection methods; the explicit verification path
and conservative chord fallback are retained. Performance parity
is not yet claimed.

### Variational biarcs

The pinned C++ implementation of `BiarcList::build_G1` uses a
chord-weighted tangent guess. The P1–P3 optimizer is instead adapted
from the authors' [2021 biarc spline paper](https://doi.org/10.14733/cadaps.2021.66-85).
Our generator fits the three objectives in Rust, then sends the
resulting fixed tangent poses to the pinned C++ `Biarc::build`.
Across 30 such biarcs (12 open and 18 periodic), the largest absolute
difference in arc lengths and signed curvatures is $1.23\times10^{-15}$. The integrated objectives
also agree at the corresponding poses. This checks the geometry, not
optimizer parity with C++.

Independent tests cover the paper's example waypoint sets, rounded P1
and P3 reference targets where reproduced, analytically minimal turning
on right-angle data, derivative finite differences, local stationarity,
rigid-motion and scale invariance, periodic seam continuity, clockwise
and counterclockwise circles, a zero-winding loop, cyclic reindexing,
and 700-point open and closed splines. The underlying
nonlinear solver and smoothing schedule differ from the published
IPOPT experiments; the nonconvex bending-energy target can converge to
a different local minimum, and the P2 result is reported as the exact,
unsmoothed turning integral.

### Regular ISO offset queries

The pinned adapter also calls the original `closest_point_ISO` and
`intersect_ISO` methods for 32 projection and 16 intersection cases.
The corpus includes both offset signs, regular offsets beyond the
radius of curvature (reversed tangent), and zero-offset intersections.
The frozen reference parameters are base arc lengths; Rust converts
its offset parameters back to base arc lengths before comparison.

- Intersection counts match in all 16 cases (13 contacts in total).
  The largest base-parameter difference is $4.50\times10^{-10}$.
- 19 of the 32 projection distances agree within the comparison
  tolerance ($10^{-8}$ times the curve scale); the largest discrepancy
  among these cases is $9.12\times10^{-13}$.
- In the remaining 13 cases, Rust returns a smaller distance than
  the point at the upstream returned base parameter. The largest
  decrease in this corpus is about 0.07594 length units.

The upstream offset projection iteration in the pinned
[Clothoid.cc](https://github.com/ebertolazzi/Clothoids/blob/dafdc29acee5c4f25e777c6cffe56ecb39b0ec11/src/Clothoid.cc)
uses a signed-speed factor $1+d\kappa$, whereas its ISO position
evaluation has derivative $(1-d\kappa)\mathbf T$. It can also
return a point evaluated before its final parameter update. We
therefore compare the actual upstream curve point evaluated at its
returned parameter. Rust uses the correct offset arc-length geometry.
Every projection is cross-checked with the bounded distance search;
the cases with lower distances are additionally checked against
10,001 independently sampled base-parameter offset positions.
The reported differences are specific to this pinned revision and
corpus, not a general claim about upstream.

### Singular ISO offset queries

The same C++ ISO adapter evaluates 16 projection cases and five
intersection cases with internal or endpoint cusps, reversed
traversal and collapsed circular arcs. For comparison, base
arc-length parameters are mapped to the piecewise offset arc length.

- Offset position evaluation at the C++ projection parameters agrees
  within $5.17\times10^{-15}$.
- In all 16 cases, the tolerance-verified Rust distance is no greater
  than the distance to the evaluated upstream returned parameter.
  Twelve are closer by more than $10^{-9}$; the largest decrease is
  approximately 0.0438 length units.
- All eight distinct offset-parameter intersection pairs agree within
  $4.87\times10^{-11}$. Nine C++ base-parameter pairs on a collapsed
  circle map to one contact on the zero-length offset.

Analytical regression tests also verify an exact cusp contact,
intersections with another curved offset, a collapsed point on a
multi-turn circle, one-sided tangent reversal, arc-length inversion,
and bounding-box containment. These are results for the pinned
corpus, not a claim of exact upstream solver behavior at all
singularities.

### Dubins paths and polylines

- All 83 two-point Dubins fits select the same family as the pinned
  C++ implementation, with all six families represented. The largest
  absolute length (total or individual arc) difference is
  $3.56\times10^{-15}$; the largest heading derivative difference
  is $4.45\times10^{-15}$.
- The 8 one-degree three-point sampling cases agree within
  $8.89\times10^{-16}$ in length. The 8 refined Rust fits match or
  improve on the C++ trichotomy search run with angular tolerance
  $10^{-8}$ radians. On the single-circle case the Rust search tests
  the exact geometric degeneracy and avoids an extra full turn.
- For 9 polyline queries, total length, bounding boxes, sampling,
  nearest point and distance agree within $2.94\times10^{-14}$.
  The C++ linear-scan projection branch in the pinned
  [PolyLine.cc](https://github.com/ebertolazzi/Clothoids/blob/dafdc29acee5c4f25e777c6cffe56ecb39b0ec11/src/PolyLine.cc)
  adds the previous best segment's cumulative length instead of
  the current segment's; 5 reference parameters differ as a result.
  Rust verifies its returned global parameter evaluates to the
  reported closest point.

The refined three-point method is a Rust adaptation of the same
one-dimensional constrained problem, not a translation of every C++
optimization variant. Polyline approximation uses the exact circular
sagitta or a conservative curvature bound; vertex counts need not match
the upstream heuristic.

### Additional constructors

The original C++ circle, biarc and G¹ list constructors are called
directly in the adapter. Across 34 circle constructions, 45 three-point
biarcs and 5 waypoint lists, the largest absolute length, curvature,
curvature-rate or angle differences (respectively, as applicable) are

| Corpus | Cases | Maximum parameter difference |
| --- | ---: | ---: |
| Circular arc fits | 34 | $2.45\times10^{-14}$ |
| Three-point biarcs | 45 | $2.11\times10^{-14}$ |
| G¹ lists | 5 | $9.95\times10^{-14}$ |

For the forward problem, 21 endpoints are generated independently
using known clothoid parameters and the pinned C++ evaluator. The
Rust fit preserves the initial curvature exactly, reconstructing
the source length and curvature rate to within $2.23\times10^{-15}$
in this corpus. All endpoints pass the normalized geometric check.

In the pinned [Fresnel.cc](https://github.com/ebertolazzi/Clothoids/blob/dafdc29acee5c4f25e777c6cffe56ecb39b0ec11/src/Fresnel.cc)
forward method, the residual subtracts the trial curvature recorded
in the derivative structure from the class curvature just updated
by the trial G¹ fit. It therefore does not compare against the
requested curvature. On 18 of the 21 cases the method reports
success but the initial curvature differs from the input (maximum
absolute difference approximately 0.0596). Rust uses the requested
dimensionless curvature as the residual target. The comparison
against independently known source parameters, rather than the
invalid trial result, is the authority for this test.

### Differential geometry and fit sensitivities

The adapter evaluates 48 clothoid derivative and diagnostic cases,
including lines, circles, inflections and ISO offsets. The first
three base position derivatives, first two ISO derivatives,
heading/curvature extrema and total variations, and squared
curvature integral agree within $1.34\times10^{-15}$.

For 21 G¹ fits, the gradients and Hessians of $L,\kappa_0,\kappa',A,B$
agree with the pinned C++ `build_G1_DD` outputs within
$7.39\times10^{-11}$. An independent finite-difference test checks
both derivative orders.

The pinned [Fresnel.cc](https://github.com/ebertolazzi/Clothoids/blob/dafdc29acee5c4f25e777c6cffe56ecb39b0ec11/src/Fresnel.cc)
scalar third-tangent formulas (also used by the scalar ISO third
derivatives) differ from direct Frenet differentiation when
$\kappa'\ne 0$. In this corpus, 30 scalar third-tangent and 30
scalar ISO third-derivative evaluations differ. The pinned
[Clothoid.cc](https://github.com/ebertolazzi/Clothoids/blob/dafdc29acee5c4f25e777c6cffe56ecb39b0ec11/src/Clothoid.cc)
jerk and snap integral polynomials also differ from their documented
squared-derivative integrals in 32 and 24 evaluations, respectively.
Rust uses the analytic Frenet derivatives and the exact integrals
of their squared norms; the independent finite-difference and
Simpson integration tests adjudicate the discrepancies. Constant
curvature and straight-line cases agree.

## Endpoint states, quasi-G² smoothing and restricted list queries

The 22 frozen cases in `upstream_list_completion.csv` come from
`ClothoidList::build_G2`, `smooth_quasi_G2`, and the segment-index
and arc-length restricted closest-point methods. Regenerate them with:

```sh
python3 scripts/upstream/generate_list_completion.py /tmp/clothoid-upstream-build/reference
```

The four endpoint-state constructions, four smoothed lists (comparing
their individual arc lengths, curvatures, curvature rates and headings)
and 13 in-range projections agree with the original authors' reference
within a maximum absolute difference of $5.05\times10^{-10}$ across
the compared quantities.

The pinned [ClothoidList.cc](https://github.com/ebertolazzi/Clothoids/blob/dafdc29acee5c4f25e777c6cffe56ecb39b0ec11/src/ClothoidList.cc)
has three bookkeeping discrepancies in the corpus:

- After smoothing, the aggregate list length is stale for three
  nonstraight lists, although their individual segment lengths agree.
- The same-segment arc-length query does not assign its output segment
  index (four cases).
- The multi-segment query can include the untrimmed final segment:
  for $s\in[0.2,2.3]$ on a horizontal line and query $(3.9,0.5)$,
  upstream returns $s=3$, while the correct constrained minimum is $s=2.3$.

Rust rebuilds cumulative lengths after refitting, reports a valid
segment index and clips each candidate to the selected range.
Closed smoothing processes the last-to-first join in traversal order,
and the reported residual is recomputed after each sweep.
Independent tests cover seam crossing, normal-coordinate rejection
at nonorthogonal boundary minima, prescribed nonzero curvatures on a
known spiral, collisions including overlaps, and the two-point
endpoint-state construction.

## Final method-level parity

The 59 cases in `upstream_final_parity.csv` compare 46 fixed-end or
fixed-start Dubins range-angle sets, eight ellipse-based three-point
paths, and five curvature-profile lists including upstream
`get_STK`/`get_XY` node data.

- Range-angle sets agree modulo $2\pi$ to $2.03\times10^{-15}$ radians.
- Seven ellipse lengths agree within $3.56\times10^{-15}$; the eighth
  is a known unit circle, for which both solvers choose the middle
  heading $0.73$ but upstream adds an extra full turn. Rust recovers
  the original length $2.02$ rather than $2.02+2\pi$.
- Curvature-profile lengths and node states agree within
  $2.67\times10^{-15}$ across the compared values.

The range and ellipse algorithms follow the upstream
[Dubins.cc](https://github.com/ebertolazzi/Clothoids/blob/dafdc29acee5c4f25e777c6cffe56ecb39b0ec11/src/Dubins.cc)
and [Dubins3p_ellipse.cc](https://github.com/ebertolazzi/Clothoids/blob/dafdc29acee5c4f25e777c6cffe56ecb39b0ec11/src/Dubins3p_ellipse.cc)
equations. Rust isolates polynomial roots on bounded tangent and
reciprocal half-angle charts, avoiding an external quartic solver.
Additional tests check exact table round trips, endpoint records,
append rollback and cache isolation, sampling bounds, and cusp cuts.

```sh
python3 scripts/upstream/generate_final_parity.py /tmp/clothoid-upstream-build/reference
```

## Performance comparison

After building the pinned test adapter, run:

```sh
/tmp/clothoid-upstream-build/reference --bench
cargo bench --bench evaluation
cargo bench --bench spatial
```

Release-candidate measurements on the same x86_64 macOS host and same
workloads. The Rust baseline is commit
[`b537506`](https://github.com/AlexandreBinninger/clothoid-rust/commit/b537506)
before the numerical and query optimizations, rebuilt with the expanded
benchmark. Rust columns are medians of three interleaved runs, each a
median of five batches. The pinned C++ column is one run with five
batches. Upstream's CMake release flags use `-Os`, the adapter uses
`-O2`, and Rust uses Cargo's default optimized benchmark profile.
These are indicative local measurements, not controlled compiler-level
comparisons or performance guarantees.

| Operation | Pinned C++ | Prior Rust | Release candidate | Rust speedup |
| --- | ---: | ---: | ---: | ---: |
| Near-straight position | 1.88 µs | 40.7 ns | 31.6 ns | 1.29× |
| Moderate position | 110.7 ns | 258.7 ns | 224.7 ns | 1.15× |
| Oscillatory position, no stationary point | 91.4 ns | 97.8 ns | 70.4 ns | 1.39× |
| Oscillatory position, stationary point | 111.4 ns | 151.8 ns | 118.1 ns | 1.29× |
| G¹ fitting | 891.0 ns | 916.2 ns | 944.0 ns | 0.97× |
| G² three-arc fitting | 3.87 µs | 4.41 µs | 4.43 µs | 1.00× |
| G² fixed outer lengths | 3.91 µs | 4.07 µs | 4.11 µs | 0.99× |
| G² two-arc fitting | 4.00 µs | 5.86 µs | 5.32 µs | 1.10× |
| G² CLC fitting | 2.37 µs | 5.12 µs | 4.66 µs | 1.10× |
| Ordinary clothoid projection | 3.03 µs | 24.18 µs | 17.26 µs | 1.40× |
| Multi-turn projection | 2.16 µs | 4.93 µs | 2.01 µs | 2.45× |
| Clothoid intersection (cold) | 104.38 µs | 723.10 µs | 247.85 µs | 2.92× |
| Clamped spline (32 arcs) | 372.45 µs | 88.70 µs | 79.73 µs | 1.11× |
| Clamped spline (128 arcs) | 9.76 ms | 307.53 µs | 287.86 µs | 1.07× |
| Spline projection (warm, 256 arcs) | 116.59 µs | 45.38 µs | 5.39 µs | 8.42× |
| Spline intersection (warm, 256 arcs) | 12.34 µs | 9.08 µs | 9.47 µs | 0.96× |

The release candidate uses generated high-accuracy canonical Fresnel
primitives, tighter quadrature dispatch, scalar endpoint asymptotics,
cached G¹ moments, a fast ordinary-angle path, shared tangent-triangle
endpoints and reused Newton residuals. Projection also reuses candidate
positions and classifies convex distance windows. The biggest measured
improvements over the preceding Rust version are warm spline projection,
cold intersections and multi-turn projection. G¹/G² fitting and warm
spline intersection are roughly unchanged within local timing variability.

Ordinary individual-curve projection, cold intersection and moderate
position evaluation remain slower than the pinned C++ implementation
on these workloads. Near-straight evaluation, clamped spline construction
and warm spline projection are faster here. The banded Newton spline
solver has different computational complexity from the upstream P1 solver;
compiler and numerical-policy differences also matter.

Rust additionally validates inputs and verifies fitted endpoints.
The fixed-length benchmark prescribes first and last lengths of 0.8 and
2.0. The cold intersection case reconstructs both curves each iteration.
The clamped spline workloads use $y=\sin x$ over $x\in[0,8]$ with
32 or 128 waypoint intervals and the exact endpoint tangents.
Warm projection and intersection use the same 256-interval spline
and a transverse line; broad-phase caches are warmed before timing.

For larger lists, see the [AABB spatial benchmarks](spatial.md),
which compare Rust's hierarchy against a cached linear broad phase.

## Please cite the original authors

For work using this port, please cite the original papers by Enrico
Bertolazzi, Marco Frego and their coauthors, in particular
[G¹ fitting with clothoids](https://doi.org/10.1002/mma.3114),
[G² Hermite interpolation](https://doi.org/10.1016/j.cam.2018.03.029), and
[Interpolating clothoid splines with curvature continuity](https://doi.org/10.1002/mma.4700).
See [credits.md](credits.md) for the full original research list.
