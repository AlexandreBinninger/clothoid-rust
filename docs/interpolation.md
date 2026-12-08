# Hermite interpolation

This chapter forms part of the native Rust port of the original
[Clothoids](https://github.com/ebertolazzi/Clothoids) library by
**Enrico Bertolazzi and Marco Frego**. Their pioneering work on G¹ and
G² Hermite interpolation supplies the formulation and scientific
foundation of the port.

A G¹ fit matches positions and tangent directions. A G² fit additionally
matches signed curvature. Headings are tangent directions (radians,
counterclockwise positive), not prescribed unwrapped heading changes.

![Comparison of a single G1 clothoid and a three-arc G2 fit, with their corresponding curvature profiles](assets/hermite-fitting.svg)

*Same endpoint poses, different constraints. A single clothoid has
one linear curvature profile; three arcs can additionally meet
the specified endpoint curvatures while retaining continuous curvature
at the joins.*

## G¹ fitting — reduce the problem to one unknown

`Clothoid::fit_g1(start, end)` uses a chord-aligned frame with unit
chord length. Let $D$ be the physical chord length, $\omega$ its
direction, and $\phi_0,\phi_1$ the principal endpoint angles relative
to the chord. The total heading change is $\delta=\phi_1-\phi_0$.

With $t=s/L$ and unknown curvature parameter $A$, the normalized
heading is

$$
\theta(t)=\phi_0+(\delta-A)t+At^2,\qquad 0\le t\le1.
$$

Define the Fresnel moments at parameters $(2A,\delta-A,\phi_0)$ as
$M_k=M_k(2A,\delta-A,\phi_0)$. The lateral displacement must vanish:

$$
g(A)=\operatorname{Im}(M_0)=0,
\qquad
g'(A)=\operatorname{Re}(M_2-M_1).
$$

The first guess $A_0=3(\phi_0+\phi_1)$ follows from linearizing the
sine. Damped Newton iteration is fast for typical configurations;
a bounded bracket search with safeguarded Newton/bisection handles
failures or backward roots.

Once a root with $H=\operatorname{Re}(M_0)>0$ is found, the dimensional
clothoid follows immediately:

$$
\boxed{
L=\frac{D}{H},\qquad
\kappa_0=\frac{\delta-A}{L},\qquad
\kappa'=\frac{2A}{L^2}
}
$$

The ordinary branch uses principal chord-relative angles.
Exact opposite-direction angle ties are mapped to $+\pi$.
When both angles have magnitude greater than $3\pi/4$ and lie on
opposite sides of the $\pm\pi$ seam, the solver also tests an
adjacent lift of the end heading and chooses the shorter successful
curve. This avoids almost closed loops for geometrically nearly
identical backward directions. It is a deliberate difference from
the upstream branch convention; globally shortest curves and
user-specified winding numbers are not guaranteed.

The solver checks dimensional position and tangent before returning
success.

## Three-clothoid G² fitting — make curvature continuous

`G2Curve::fit(start, end)` (also `fit_g2`) now follows the
`G2solve3arc` parameterization and initialization from the original
[ClothoidG2.cc](https://github.com/ebertolazzi/Clothoids/blob/dafdc29acee5c4f25e777c6cffe56ecb39b0ec11/src/ClothoidG2.cc)
by Enrico Bertolazzi and Marco Frego.

![Automatic and fixed outer-length three-clothoid solutions through identical endpoint states, comparing their curvature profiles](assets/g2-fixed-lengths.svg)

*The outer lengths are selectable; the middle clothoid solves
the remaining position and curvature-continuity constraints.*

### The midpoint parameterization

Scale by half the physical chord $\lambda=D/2$. In the normalized
frame, the endpoints are $(-1,0)$ and $(1,0)$ and the prescribed
curvatures are $K_0=\lambda\kappa_0$ and $K_1=\lambda\kappa_1$.

Let $s_0,s_1$ be the normalized lengths of the first and last
clothoids, $h$ half the middle clothoid's length, and $\psi$
the heading at its midpoint. The unknown join curvatures $U,V$
are eliminated by integrating the piecewise-linear curvature
from each endpoint to the midpoint:

$$
\begin{pmatrix}
2s_0+3h&h\\ h&3h+2s_1
\end{pmatrix}
\begin{pmatrix}U\\ V\end{pmatrix}
=
\begin{pmatrix}
4(\psi-\phi_0)-2s_0K_0\\
4(\phi_1-\psi)-2s_1K_1
\end{pmatrix}.
$$

This system is algebraically equivalent to upstream's expanded
coefficients. Its determinant is strictly positive for positive
lengths. Define the Fresnel phase coefficients

$$
\begin{aligned}
a_0&=s_0(U-K_0), & a_1&=s_1(K_1-V),\\
a_m&=\frac{h}{2}(V-U), & b_m&=\frac{h}{2}(U+V).
\end{aligned}
$$

Integrating the last arc backwards from its endpoint and the
middle arc in its two halves gives the two real position equations,
expressed as a complex equation:

$$
\begin{aligned}
0={}&s_0 M_0(a_0,s_0K_0,\phi_0)
+s_1 M_0(a_1,-s_1K_1,\phi_1)\\
&+h\bigl[M_0(a_m,b_m,\psi)+M_0(a_m,-b_m,\psi)\bigr]-2.
\end{aligned}
$$

Newton iteration solves for $(h,\psi)$, using the analytic
Jacobian. Differentiate the join-curvature linear system and use
the Fresnel moment identities

$$
\frac{\partial M_0}{\partial a}=\frac{\mathrm{i}}2 M_2,\qquad
\frac{\partial M_0}{\partial b}=\mathrm{i}M_1,\qquad
\frac{\partial M_0}{\partial c}=\mathrm{i}M_0.
$$

The physical lengths are then $\lambda s_0$, $2\lambda h$,
and $\lambda s_1$. The arcs are constructed sequentially so
position, heading and curvature share the exact stored values
at each join. The dimensional endpoint state is validated.

### Selecting the outer lengths

The original automatic solver starts from a normalized $G^1$
clothoid guess $G$ of length $L_G$. For each end, begin with
$s_i=L_G/3$ and limit it in two stages:

$$
\begin{aligned}
s_i&\leftarrow\min\!\left(s_i,\frac{2d_{\max}}{\lvert K_i-K_{Gi}\rvert}\right),\\
s_i&\leftarrow\min\!\left(s_i,\frac{2D_{\max}}{\lvert K_i+K_{Gi}\rvert+s_i\lvert K'_G\rvert}\right).
\end{aligned}
$$

A zero denominator imposes no additional restriction. Here
$K_{Gi}$ and $K'_G$ are the guess's endpoint curvature and
curvature rate in the normalized frame. The outer lengths are
then multiplied by upstream's heading-dependent factor

$$
\cos^3\!\left(\frac{\pi}{2}
\left(\frac{\lvert\phi_1-\phi_0\rvert}{2\pi}\right)^4\right).
$$

The initial midpoint unknowns are
$h=(L_G-s_0-s_1)/2$ and $\psi=\theta_G(s_0+h)$.

The optional `fit_g2_with_angle_limits` (or
`G2Curve::fit_with_angle_limits`) exposes the upstream approximate
angular controls $D_{\max}$ and $d_{\max}$, in radians.
Nonpositive values select defaults of $\pi$ and $\pi/8$;
positive values are clamped to $2\pi$ and $\pi/4$, respectively.
These control the initial outer-length selection, **not** hard
constraints on the final path's heading.

### Prescribed physical outer lengths

`fit_g2_fixed_lengths` (or `G2Curve::fit_fixed_lengths`)
accepts the first and last physical arc lengths. The same
midpoint equations solve the middle length and join curvatures.
Unlike the automatic heuristic, the outer lengths are not changed;
the returned first and last lengths exactly equal the supplied
floating-point values.

```rust
use clothoid::{CurveSample, Pose, fit_g2, fit_g2_fixed_lengths,
               fit_g2_with_angle_limits};

let start = CurveSample { pose: Pose::default(), curvature: 0.0 };
let end = CurveSample { pose: Pose::new(4.0, 2.0, 0.8), curvature: 0.0 };

let automatic = fit_g2(start, end).unwrap();
let fixed = fit_g2_fixed_lengths(start, end, 0.8, 2.0).unwrap();
let controlled = fit_g2_with_angle_limits(start, end, 1.0, 0.2).unwrap();

assert_eq!(fixed.segments()[0].length(), 0.8);
assert_eq!(fixed.segments()[2].length(), 2.0);
```

All three functions return the same `G2Curve` type and support
global arc-length sampling and conversion to a composite.

### Robustness and limitations

The upstream-style solver uses undamped Newton iteration with
at most 100 iterations, but checks a stricter position residual
and rejects nonpositive final segment lengths. Headings use
our existing chord-relative $G^1$ branch convention.

If the automatic upstream solve fails, `fit_g2` retains the
previous Rust fixed-ratio fallback: it chooses fractions
$(f,1-2f,f)$ and solves for total length and the contrast between
the two interior curvatures. This uses bounded damped
Newton/multistart with several ratios, retaining the previous API's
behavior on difficult cases. The explicit angle-control and
fixed-length functions **do not** use that fallback; they either
return the requested construction or an error.

None of the solvers claims global convergence or shortest-path
optimality. Constrained winding and additional optimization
targets remain future work.

For endpoint data admitting simpler connections, the two-arc and
clothoid–line–clothoid solvers below are also available.
For multi-point interpolation, see [splines.md](splines.md).
See [upstream-comparison.md](upstream-comparison.md) for measured
agreement of lengths, join curvatures and endpoint states.

## Two-clothoid and clothoid–line–clothoid fitting

![Two clothoids and a clothoid–line–clothoid path connecting identical endpoint states, showing their distinct curvature profiles](assets/g2-alternatives.svg)

*Both constructions satisfy the same endpoint positions, tangents
and curvatures. The two-arc construction adjusts one interior
curvature; the CLC construction makes both interior curvatures zero.*

These are direct Rust adaptations of `G2solve2arc` and `G2solveCLC`
in the original
[ClothoidG2.cc](https://github.com/ebertolazzi/Clothoids/blob/dafdc29acee5c4f25e777c6cffe56ecb39b0ec11/src/ClothoidG2.cc)
by Bertolazzi and Frego. They have more restrictive existence
conditions than the three-clothoid family.

### Two-arc formulation

Following upstream, scale by half the chord $\lambda=D/2$, so
the normalized endpoints are $(-1,0)$ and $(1,0)$.
Define normalized curvatures $K_i=\lambda\kappa_i$ and
$\delta=\phi_1-\phi_0$. If $L$ is the normalized total length and
$\alpha$ is the first arc's length fraction, then the unknown
normalized join curvature is

$$
K_*=\frac{2\delta}{L}-\alpha K_0-(1-\alpha)K_1.
$$

Let $\Delta K=K_1-K_0$ and define

$$
\begin{aligned}
A(x,L)&=x\bigl[L(x\Delta K-K_0-K_1)+2\delta\bigr],\\
G(x,L,\phi,K)&=x M_0\bigl(A(x,L),xKL,\phi\bigr).
\end{aligned}
$$

The two real equations are the complex displacement constraint

$$
G(\alpha,L,\phi_0,K_0)-
G(\alpha-1,L,\phi_1,K_1)=\frac{2}{L}.
$$

The negative fraction evaluates the second arc backwards from the
last endpoint. The analytic Jacobian uses the same Fresnel moments
as three-arc fitting. Upstream's affine-invariant damped Newton
iteration starts from $(\alpha,L)=(1/2,2)$, enforcing
$0<\alpha<1$ and $L>0$. The dimensional lengths are
$\lambda L\alpha$ and $\lambda L(1-\alpha)$.

### Clothoid–line–clothoid (CLC) formulation

The straight middle segment must join both clothoids at zero curvature.
Let $\psi$ be its chord-relative tangent direction and set

$$
D_0=\psi-\phi_0,\qquad D_1=\psi-\phi_1,\qquad
X_i+\mathrm{i}Y_i=M_0(2D_i,-2D_i,D_i).
$$

With the same normalization as above, the transverse displacement
equation reduces to one unknown:

$$
F(\psi)=\frac{D_0}{K_0}Y_0-\frac{D_1}{K_1}Y_1-\sin\psi=0.
$$

This is the original CLC equation divided by $K_0K_1$.
Use damped Newton iteration starting at $\psi=0$, with the
derivative computed analytically from the Fresnel moments.
The physical segment lengths are

$$
\begin{aligned}
\ell_0 &= 2\lambda\frac{D_0}{K_0},\\
\ell_m &= 2\lambda\left(\cos\psi+
\frac{D_1}{K_1}X_1-\frac{D_0}{K_0}X_0\right),\\
\ell_1 &= -2\lambda\frac{D_1}{K_1}.
\end{aligned}
$$

Both endpoint curvatures must be nonzero, and all three lengths
must be strictly positive. The middle segment is stored as an
exact line, so its curvature and curvature rate are exactly zero.

### Choosing a construction

```rust
use clothoid::{CurveSample, Pose, fit_g2_two_arc, fit_g2_clc};

let start = CurveSample {
    pose: Pose::new(0.0, 0.0, -0.4),
    curvature: 1.3,
};
let end = CurveSample {
    pose: Pose::new(3.308741647, 1.962437855, 1.445),
    curvature: 1.1,
};

let two = fit_g2_two_arc(start, end).unwrap();
let clc = fit_g2_clc(start, end).unwrap();
```

Both alternatives return a validated `CompositeCurve`, with
`segments()`, global arc-length sampling, offset and query APIs.
They do not silently fall back to another family when no valid
solution is found. If a restricted solver fails, try the more
flexible `fit_g2`. The two-arc solver can also split a valid single
clothoid in the rank-deficient case where the join is arbitrary.

Like the existing Hermite solvers, these functions interpret headings
modulo $2\pi$ using principal chord-relative angles. They use upstream's
initial guesses and line search, with a stricter position residual
and final dimensional endpoint and join checks. They are not
global existence or shortest-path solvers.

See the [upstream comparison](upstream-comparison.md) for the
reproduced convergence results and numerical residuals.

## Additional curve constructors

![Forward clothoid, ordered three-point circle and biarc, and G1 list](assets/additional-constructors.svg)

### Forward clothoid interpolation

The forward problem in the original Clothoids library prescribes
initial position, tangent and curvature $\kappa_0$, and final
position, leaving the final tangent free. The unknown final heading
is solved within the normalized G¹ family. For chord length $D$
and chord-relative endpoint angles $\phi_0$, $\phi_1$, solve

$$
F(\phi_1)=D\,\kappa_{\mathrm{G1},0}(\phi_0,\phi_1)
          -D\,\kappa_0=0.
$$

The upstream cubic angle guess initializes a damped Newton iteration
using the analytic G¹ curvature Jacobian. A bounded bracketed search
is available if Newton does not converge. The port retains the
requested initial curvature exactly and checks the final position.
The principal terminal-angle domain is used; a general search over
multi-turn branches is not attempted.

```rust
use clothoid::{Clothoid, Point, Pose};

let start = Pose::new(0., 0., 0.2);
let curve = Clothoid::fit_forward(start, 0.15, Point::new(2., 1.)).unwrap();
assert_eq!(curve.initial_curvature(), 0.15);
```

### Line and circle construction

`Clothoid::segment_between(p0, p1)` constructs a line between
distinct positions. For a circle through an initial pose and a
final position, let $\delta$ be the principal angle from the initial
tangent to the chord. Then

$$
L=\frac{D}{\operatorname{sinc}(\delta)},\qquad
\kappa=\frac{2\sin\delta}{D}.
$$

`Clothoid::fit_circle_g1` implements this relation, including the
straight limit. Exactly backward chords have no finite solution.
For three ordered points, `fit_circle_three_points` takes the signed
angle between the two consecutive chord directions as the half turn
$\delta$ and infers the start tangent from the overall chord.
It verifies that the middle point lies on the traversed arc, not just
on its supporting circle.

### Three-point biarc and G¹ waypoint lists

Given successive chord lengths $D_a,D_b$ and signed chord turn
$\omega$, the upstream three-point biarc splits the turn magnitude
into half turns $a+b=|\omega|$. It solves the stationarity equation

$$
\frac{\sin a+a\cos a}{D_a}
=
\frac{\sin b+b\cos b}{D_b}.
$$

Halley's method uses the length-weighted initial guess, with a
bracketed fallback near non-monotone configurations. Both arcs pass
through the middle point with a shared tangent. The method seeks a
stationary bending-energy interpolant; near sharp reversals there may
be more than one stationary solution.

```rust
use clothoid::{Biarc, CompositeCurve, Point};

let points = [
    Point::new(0., 0.),
    Point::new(1., 0.8),
    Point::new(2.8, 0.6),
];
let biarc = Biarc::fit_three_points(points[0], points[1], points[2]).unwrap();
let curve = CompositeCurve::interpolate_g1(&points).unwrap();
```

Following `ClothoidList::build_G1`, the latter method uses
three-point biarcs to estimate knot angles, then fits one G¹
clothoid per interval. A repeated first point at the end imposes
a shared seam tangent. Use `CompositeCurve::from_g1_poses` when all
waypoint headings are explicitly known. Unlike the G² spline
constructors, curvature may jump at the intermediate knots.

The forward method and these constructors derive from the original
[Bertolazzi and Frego Clothoids implementation](https://github.com/ebertolazzi/Clothoids/tree/dafdc29acee5c4f25e777c6cffe56ecb39b0ec11/src).
See the [comparison report](upstream-comparison.md#additional-constructors)
for validation.

## Please cite the original authors

If you use these methods, please cite Bertolazzi and Frego’s
[G¹ fitting with clothoids](https://doi.org/10.1002/mma.3114),
[On the G² Hermite interpolation problem with clothoids](https://doi.org/10.1016/j.cam.2018.03.029)
and [Interpolating clothoid splines with curvature continuity](https://doi.org/10.1002/mma.4700).
See the [full acknowledgements and bibliography](credits.md).
