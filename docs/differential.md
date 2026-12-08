# Differential geometry and fit sensitivities

Part of the native Rust **port of the original
[Clothoids](https://github.com/ebertolazzi/Clothoids)** library by
**Enrico Bertolazzi and Marco Frego**, whose mathematical research
and implementation form the scientific basis of the port.

![Euler spiral and its linear curvature law](assets/euler-spiral.svg)

## Analytic derivatives

For a clothoid parameterized by arc length $s$, let

$$
\mathbf T=(\cos\theta,\sin\theta),\qquad
\mathbf N=(-\sin\theta,\cos\theta),\qquad
\kappa(s)=\kappa_0+\kappa' s.
$$

Differentiating the Frenet frame gives

$$
\begin{aligned}
\mathbf r' &= \mathbf T,\\
\mathbf r'' &= \kappa\mathbf N,\\
\mathbf r''' &= -\kappa^2\mathbf T+\kappa'\mathbf N,\\
\mathbf r'''' &= -3\kappa\kappa'\mathbf T-\kappa^3\mathbf N.
\end{aligned}
$$

The heading derivatives are $(\kappa,\kappa',0)$.
`Clothoid::derivatives_at` returns the sampled state, four position
derivatives and three heading derivatives. The tangent and normal
derivatives through order three are accessible from that result.
The same method on a composite curve uses the preceding segment
at a knot; derivatives at discontinuous joins are one-sided.

For the ISO parallel $\mathbf r_d(s)=\mathbf r(s)+d\mathbf N(s)$,
set $q=1-d\kappa$, $q'=-d\kappa'$. Then

$$
\begin{aligned}
\mathbf r_d' &= q\mathbf T,\\
\mathbf r_d'' &= q'\mathbf T+q\kappa\mathbf N,\\
\mathbf r_d''' &= -q\kappa^2\mathbf T+
 (q\kappa'+2q'\kappa)\mathbf N.
\end{aligned}
$$

`offset_derivatives_at(s, d)` uses **base arc length** as its
parameter, just like the original ISO derivative methods. It remains
defined at a cusp, where $q=0$. This is different from taking
derivatives with respect to the offset's own arc length.

```rust
use clothoid::{Clothoid, Pose};

let c = Clothoid::new(Pose::default(), -0.8, 0.4, 4.).unwrap();
let d = c.derivatives_at(1.0).unwrap();
let tangent = d.position_derivatives[0];
let offset = c.offset_derivatives_at(1.0, 0.3).unwrap();
```

## Extrema, variation and integrated energies

The heading extrema are relative to the initial heading, following
the original clothoid convention. The heading is quadratic, with
a stationary point at $s=-\kappa_0/\kappa'$ when that parameter
lies inside the curve. Curvature is affine.

The following methods compute the exact smooth-arc diagnostics:

| Method | Quantity |
| --- | --- |
| `heading_change_range` | Minimum and maximum unwrapped relative heading |
| `curvature_range` | Minimum and maximum signed curvature |
| `heading_total_variation` | $\int_0^L |\kappa|\,ds$ |
| `curvature_total_variation` | $L|\kappa'|$ |
| `integral_curvature2` | $\int_0^L \kappa^2\,ds$ |
| `integral_jerk2` | $\int_0^L (\kappa^4+\kappa'^2)\,ds$ |
| `integral_snap2` | $\int_0^L (\kappa^6+9\kappa^2\kappa'^2)\,ds$ |

The latter three are the squared norms of the second, third and
fourth position derivatives. The integrals are evaluated in
midpoint-curvature coordinates using even polynomial moments,
avoiding cancellation when curvature changes sign.

## G¹ fit sensitivities

`Clothoid::fit_g1_with_derivatives` returns a fitted curve and the
gradient and symmetric Hessian of its length, initial curvature,
curvature rate, and normalized phase parameters $A=\kappa' L^2$,
$B=\kappa_0 L$. Each derivative is with respect to the two endpoint
headings, with endpoint positions held fixed.

For the normalized G¹ problem, write

$$
p(t)=(1-t)\phi_0+t\phi_1+a(t^2-t),\qquad
\int_0^1\sin p(t)\,dt=0,
$$

where $a=A/2$. Implicit differentiation gives

$$
a_i=-\frac{\int_0^1\cos p(t)\,r_i(t)\,dt}
           {\int_0^1\cos p(t)(t^2-t)\,dt},\qquad
a_{ij}=\frac{\int_0^1\sin p(t)\,p_i(t)p_j(t)\,dt}
             {\int_0^1\cos p(t)(t^2-t)\,dt},
$$

with $r_0(t)=1-t$, $r_1(t)=t$ and
$p_i(t)=r_i(t)+a_i(t^2-t)$. Weighted Fresnel moments through order
four suffice to evaluate the Hessian. These moments use bounded
quadrature on the fitted G¹ phase; the general high-frequency
Fresnel API is unchanged. By differentiating the longitudinal
integral and recovering $L$, $\kappa_0$ and $\kappa'$, the
physical parameter derivatives follow without finite differences.

```rust
use clothoid::{Clothoid, Pose};

let fit = Clothoid::fit_g1_with_derivatives(
    Pose::new(0., 0., 0.3),
    Pose::new(2., 1., 0.9),
).unwrap();

println!("length = {}", fit.curve.length());
println!("length gradient = {:?}", fit.length.gradient);
println!("length Hessian = {:?}", fit.length.hessian);
```

The derivatives describe the selected smooth angle branch. They
need not be continuous across a change of branch or a singular
implicit fit.

## Validation and scientific credit

See the [upstream comparison report](upstream-comparison.md#differential-geometry-and-fit-sensitivities)
for direct C++ derivative comparisons and independently tested
corrections to the pinned third-tangent and energy expressions.

**Please cite the original research**, particularly
Enrico Bertolazzi and Marco Frego's
[G¹ fitting with clothoids](https://doi.org/10.1002/mma.3114)
and [clothoid spline interpolation](https://doi.org/10.1002/mma.4700)
papers. See the [complete credits and citations](credits.md).
