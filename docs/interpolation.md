# Hermite interpolation

This chapter forms part of the native Rust port of the original
[Clothoids](https://github.com/ebertolazzi/Clothoids) library by
**Enrico Bertolazzi and Marco Frego**. Their pioneering work on G¹ and
G² Hermite interpolation supplies the formulation and scientific
foundation of the port.

A G¹ fit matches positions and tangent directions. A G² fit additionally
matches signed curvature. Headings are tangent directions (radians,
counterclockwise positive), not prescribed unwrapped heading changes.

## G¹ fitting

`Clothoid::fit_g1(start, end)` uses a chord-aligned frame with unit chord
length. If the endpoint chord-relative angles are phi0 and phi1, set
delta = phi1 - phi0 and represent normalized heading as

    theta(t) = phi0 + (delta-A)*t + A*t^2,  0 <= t <= 1

Solve M_0.sin = 0, where M_k are the generalized Fresnel moments.
The derivative with respect to A is M_2.cos - M_1.cos. The starting
guess 3*(phi0+phi1) follows from linearizing sin(theta). Damped Newton
iteration is fast for typical configurations; a bounded bracket scan
with safeguarded Newton/bisection handles failures or backward roots.
For a valid root with M_0.cos > 0, the physical length is
chord/M_0.cos, initial curvature is (delta-A)/length, and curvature
rate is 2*A/length^2.

The ordinary branch is defined using principal chord-relative angles.
Exact opposite-direction angle ties are mapped to +pi. When both angles
are greater than 3*pi/4 in magnitude and on opposite sides of the
±pi seam, also test the adjacent lift of the end heading and choose
the shorter successful curve. This avoids almost closed loops for
geometrically nearly identical backward directions. It is a deliberate
difference from the upstream branch convention; globally shortest
curves and user-specified winding numbers are not guaranteed.

The solver checks the final dimensional position and tangent against
the requested endpoint before returning success.

## Three-clothoid G² fitting

`G2Curve::fit(start, end)` (also `fit_g2`) is an original initial
three-arc solver. It uses the same chord normalization. It is not a
line-by-line port of upstream G2solve3arc.

Let the normalized total length be L and the three arc length fractions
be f, 1-2f, f, with 0 < f < 1/2. Let the integrated curvatures at the
four knots be p_0, p_1, p_2, p_3, where p_i equals the physical curvature
times the physical total length. The specified endpoint curvatures
determine p_0 and p_3 for a given L. The total heading change is the
trapezoidal integral of the piecewise-linear curvature:

    2*delta = f*(p_0+p_3) + (1-f)*(p_1+p_2)

Eliminate p_1+p_2 by this equation and write

    P = (delta - f*(p_0+p_3)/2)/(1-f)
    p_1 = P + w
    p_2 = P - w

The only unknowns are log(L) and the contrast w. For arc i, with length
fraction r_i and starting heading theta_i, its normalized displacement is

    L*r_i*M_0(a, b, c)
    a = r_i*(p_(i+1)-p_i)
    b = r_i*p_i
    c = theta_i

Sum the three displacements and solve the resulting two position
equations against (1,0). Their analytic 2x2 Jacobian follows from
Fresnel moment derivatives:

    dM_0/da = i*M_2/2
    dM_0/db = i*M_1
    dM_0/dc = i*M_0

A damped Newton solver uses a scaled gradient fallback when a Newton
step is unsuitable. The first initialization uses a G¹ length estimate
and a small-angle estimate of w. If that fails, bounded multistart
tries other length guesses, contrasts and outer length fractions.
The usual outer fraction is 1/3; fallbacks use 1/4, 0.4, 0.15 and 0.45.
The normalized total length is bounded by 64 and |w| by 128 to limit
search effort.

The returned three clothoids are constructed in sequence so the
position, heading and curvature are shared exactly at the joins in the
stored binary64 representation. The final dimensional position,
heading and curvature are checked before returning success. Curvature
rate is free to jump at a join.

### API and limitations

```rust
use clothoid::{CurveSample, Pose, fit_g2};

let path = fit_g2(
    CurveSample { pose: Pose::new(0.0, 0.0, 0.0), curvature: 0.0 },
    CurveSample { pose: Pose::new(4.0, 2.0, 0.8), curvature: 0.0 },
).unwrap();

let mid = path.sample(path.length() / 2.0).unwrap();
println!("{mid:?}");
```

The fixed-ratio family is intentionally restricted. Not all geometries
are guaranteed to converge, and the result is not necessarily the
shortest G² path. The upstream C++ solver uses a different parameterization
and can produce different interior joins and lengths. Two-arc and
clothoid-line-clothoid alternatives, constrained winding, broader
stress tests, and additional optimization targets are future work.
For multi-point interpolation already implemented, see [splines.md](splines.md).

See [upstream-comparison.md](upstream-comparison.md) for empirical
comparison results.

## Please cite the original authors

If you use these methods, please cite Bertolazzi and Frego’s
[G¹ fitting with clothoids](https://doi.org/10.1002/mma.3114),
[On the G² Hermite interpolation problem with clothoids](https://doi.org/10.1016/j.cam.2018.03.029)
and [Interpolating clothoid splines with curvature continuity](https://doi.org/10.1002/mma.4700).
See the [full acknowledgements and bibliography](credits.md).
