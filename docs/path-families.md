# Dubins paths and polylines

Part of the native Rust **port of the original
[Clothoids](https://github.com/ebertolazzi/Clothoids)** library by
**Enrico Bertolazzi and Marco Frego**. The geometry and reference
implementation are credited to the original authors and contributors,
particularly Mattia Piazza for the three-point Dubins research.

![Two-point Dubins, three-point Dubins and polyline approximation](assets/path-families.svg)

## Two-point Dubins problem

Given endpoint positions and headings, find a shortest forward-only
curve satisfying

$$
\lvert\kappa(s)\rvert\le k_{\max},\qquad k_{\max}>0.
$$

Following Dubins' result, there are six candidate families: LSL, RSR,
LSR, RSL, LRL and RLR. Here L and R are circular arcs of curvature
$+k_{\max}$ and $-k_{\max}$, and S a straight segment. The solver
normalizes the chord by $k_{\max}$, works with unit-radius turning
circles, then converts lengths back to physical units. For the CSC
families with equal turn signs, the middle length is simply the
distance between their centers. For opposite turn signs, with
normalized center separation $D\ge 2$, it is $\sqrt{D^2-4}$.
For CCC, the intermediate center lies on both radius-two circles
about the endpoint centers. Both candidates are checked.

```rust
use clothoid::{Dubins, Pose};

let start = Pose::new(0., 0., 0.4);
let end = Pose::new(3., 0.5, -0.7);
let path = Dubins::fit(start, end, 1.).unwrap();
println!("{:?}: {}", path.solution_type(), path.length());
```

The three stored arcs retain zero-length parts (for example, a straight
line or a single circle). Sampled and composite geometry omit empty
parts; a wholly zero-length path cannot be converted into a nonempty
`CompositeCurve`. `range_angles_begin` and `range_angles_end` expose the original
family-boundary polynomial candidates, sorted and deduplicated in
$[0,2\pi)$. Length gradients with respect to endpoint angles
are available within the active family; at switches and tangencies
they need not be defined. These paths are $G^1$, not necessarily
$G^2$ continuous.

## Three-point Dubins problem

The intermediate position $p_m$ is fixed but its heading $\theta_m$
is free. The problem reduces to

$$
\min_{\theta_m\in[0,2\pi)}
\left[L_D(p_0,\theta_0;p_m,\theta_m)
     +L_D(p_m,\theta_m;p_1,\theta_1)\right],
$$

where $L_D$ is the two-point Dubins length. The objective can switch
families or be discontinuous. The original 2024 paper by Piazza,
Bertolazzi and Frego studies non-smooth numerical optimization for
this problem.

```rust
use clothoid::{Dubins3p, Point, Pose};

let start = Pose::new(0., 0., 0.4);
let end = Pose::new(3., 0.5, -0.7);
let path = Dubins3p::fit(start, Point::new(1., 1.), end, 1.).unwrap();
let middle = path.sample(path.middle_parameter()).unwrap();
let composite = path.as_composite().unwrap();
```

`fit_sampled` implements the upstream one-degree sampling method;
`fit_sampled_with_count` selects another uniform sample count.
`fit` searches the same periodic domain, additionally including
geometric tangent and feasibility boundaries of both legs, then
refines sampled local minima. It evaluates the length without building
curve objects until a heading has been selected. The result is a
numerical optimum, not a certificate of global optimality for all
data. `range_angles` returns the union of both legs' original range-angle
candidates. `fit_ellipse` ports the upstream four-turning-center-pair
geometric construction, evaluating each admissible quartic candidate
with the native Dubins solver. It is an alternative heuristic and may
return a longer path or fail on degenerate data. The individual
pattern-search/trichotomy/bracketing strategy combinations are not
separately exposed.

## PolyLine

A `PolyLine` is an ordered sequence of straight segments with shared
arc-length indexing, $G^0$ continuity and the same cached AABB
hierarchy as other composite curves.

```rust
use clothoid::{Clothoid, PolyLine, Point, Pose};

let line = PolyLine::from_points(&[
    Point::new(0., 0.),
    Point::new(2., 0.),
    Point::new(2., 1.),
]).unwrap();
let closest = line.project(Point::new(1., -0.3)).unwrap();

let smooth = Clothoid::new(Pose::default(), -0.4, 0.3, 5.).unwrap();
let approximation = PolyLine::from_clothoid(&smooth, 0.01).unwrap();
```

For circular arcs the maximum sagitta of a chord of length parameter
$h$ is

$$
e=\frac{2\sin^2(|\kappa|h/4)}{|\kappa|}.
$$

For general clothoids, a conservative spatial deviation bound from
a unit-speed curve to its linearly parameterized chord is

$$
e\le \frac{K h^2}{8},\qquad
K=\max(|\kappa(0)|,|\kappa(L)|).
$$

Using these bounds and a half-turn limit per chord avoids aliasing
multi-turn curves. Composite approximation preserves segment joins.
`push_point` appends a nonduplicate vertex with a fresh spatial cache.
The polyline exposes positions, tangent and zero segment curvature
(with the left segment selected at internal corners), projections,
bounds, intersections, trimming, reversal and rigid transformations.
Use `as_composite` to access further shared geometry operations;
nonzero offsets of disconnected corners require an explicit
connector convention.

## Validation and scientific credit

See the [upstream comparison report](upstream-comparison.md#dubins-paths-and-polylines)
for the 83 two-point, 16 three-point and 9 polyline cases, as well as
the independent analytical and approximation tests.

**Please cite the original research** if you use these algorithms:

- Mattia Piazza, Enrico Bertolazzi and Marco Frego, [A Non-Smooth Numerical Optimization Approach to the Three-Point Dubins Problem (3PDP)](https://doi.org/10.3390/a17080350), 2024.
- L. E. Dubins, [On Curves of Minimal Length with a Constraint on Average Curvature, and with Prescribed Initial and Terminal Positions and Tangents](https://doi.org/10.2307/2372560), 1957.
- [Full original authors' credits and citations](credits.md).
