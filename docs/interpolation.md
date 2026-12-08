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
and can produce different interior joins and lengths. Constrained winding,
broader stress tests, the upstream three-arc parameterization, and
additional optimization targets remain future work.

For endpoint data admitting simpler connections, the two-arc and
clothoid–line–clothoid solvers below are also available.
For multi-point interpolation, see [splines.md](splines.md).

See [upstream-comparison.md](upstream-comparison.md) for empirical
comparison results.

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

## Please cite the original authors

If you use these methods, please cite Bertolazzi and Frego’s
[G¹ fitting with clothoids](https://doi.org/10.1002/mma.3114),
[On the G² Hermite interpolation problem with clothoids](https://doi.org/10.1016/j.cam.2018.03.029)
and [Interpolating clothoid splines with curvature continuity](https://doi.org/10.1002/mma.4700).
See the [full acknowledgements and bibliography](credits.md).
