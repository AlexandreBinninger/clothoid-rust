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

`G2Curve::fit(start, end)` (also `fit_g2`) is a Rust-native initial
three-arc solver using the same chord normalization. It is not a
line-by-line port of upstream G2solve3arc.

Let $L$ be the normalized total length (physical length $DL$), and
choose the three arc-length fractions

$$
(r_0,r_1,r_2)=(f,1-2f,f),\qquad 0<f<\frac12.
$$

At the four knots define integrated curvatures
$p_i=\kappa_i DL$, $i=0,1,2,3$. The specified endpoint curvatures
determine $p_0$ and $p_3$ once $L$ is known. The trapezoidal integral
of piecewise-linear curvature gives the total heading change:

$$
2\delta=f(p_0+p_3)+(1-f)(p_1+p_2).
$$

Eliminate the sum of the interior curvatures:

$$
P=\frac{\delta-\frac{f}{2}(p_0+p_3)}{1-f},\qquad
p_1=P+w,\qquad p_2=P-w.
$$

The two remaining unknowns are $\log L$ and the curvature contrast $w$.
For arc $i$, its displacement in complex chord coordinates is

$$
\Delta z_i=Lr_i M_0(a_i,b_i,c_i),
\qquad
\begin{aligned}
a_i &= r_i(p_{i+1}-p_i),\\
b_i &= r_i p_i,\\
c_i &= \theta_i.
\end{aligned}
$$

We solve the two real position equations obtained from

$$
\sum_{i=0}^{2}\Delta z_i=1+0\,\mathrm{i}.
$$

The analytic $2\times2$ Jacobian follows from the Fresnel moment
identities:

$$
\frac{\partial M_0}{\partial a}=\frac{\mathrm{i}}2 M_2,\qquad
\frac{\partial M_0}{\partial b}=\mathrm{i}M_1,\qquad
\frac{\partial M_0}{\partial c}=\mathrm{i}M_0.
$$

A damped Newton solver uses a scaled gradient fallback. The first
initialization uses a $G^1$ length estimate and small-angle contrast
estimate; bounded multistart tries other lengths, contrasts and
fractions if needed. The usual fraction is $f=1/3$; fallbacks use
$1/4$, $0.4$, $0.15$ and $0.45$. Bounds $L\le64$ and
$\lvert w\rvert\le128$ limit normalized search effort.

The three arcs are constructed sequentially so position, heading
and curvature are shared exactly at the joins in stored binary64
values. The final dimensional constraints are checked. Curvature
rate may jump at a join, but curvature itself is continuous.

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
