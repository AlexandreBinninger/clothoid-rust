# Generalized Fresnel numerical method

This chapter describes the numerical implementation in the native Rust
port of [Clothoids](https://github.com/ebertolazzi/Clothoids), the original
library and mathematical work of **Enrico Bertolazzi and Marco Frego**.
We credit their research on clothoids and generalized Fresnel evaluation
as the foundation of this port; the particular numerical regimes below
are Rust-native adaptations.

## The integral at the heart of the library

The public API computes the first three complex moments of a
quadratic phase:

$$
\boxed{M_k(a,b,c)=\int_0^1 t^k
\exp\!\left(\mathrm{i}\left(\frac{a}{2}t^2+bt+c\right)\right)
\,\mathrm{d}t},\qquad k=0,1,2.
$$

The real and imaginary parts are exposed as `FresnelPair { cos, sin }`.
The position-only evaluator computes $M_0$; the other two moments
provide derivatives for interpolation solvers. Internally we write
$q=a/2$ to simplify the phase. This convention matches the
[upstream generalized Fresnel API](https://ebertolazzi.github.io/Clothoids/doxygen/html/namespace_g2lib.html).

The small phase and highly oscillatory cases need very different
numerical treatment. A single quadrature rule would either waste
work on simple curves or lose accuracy on tightly wound spirals.

![Three numerical regimes: a nearly constant cosine, a moderately oscillating integrand and a rapidly oscillating integrand with a stationary point](assets/fresnel-regimes.svg)

## Choosing the numerical method

Define the maximum absolute phase derivative

$$
D=\max\!\left(\lvert b\rvert,\lvert 2q+b\rvert\right).
$$

| Regime | Condition | Evaluation strategy |
| --- | --- | --- |
| Small phase | $\lvert q\rvert+\lvert b\rvert\le10^{-4}$ | Integrate the cubic Taylor polynomial exactly |
| Linear phase (position only) | $q=0$ | Closed-form sinc expression |
| Well-conditioned scalar phase | $D\le128$, $\lvert q\rvert\ge0.5$, $\lvert b\rvert\le4\lvert q\rvert+2$, $D<14\sqrt{\lvert q\rvert}$ | Canonical Fresnel primitive difference |
| Other moderate phases | $D\le128$ | 8-, 12- or 16-point Gauss–Legendre quadrature, at most 11 panels |
| Oscillatory phase | $D>128$ | Asymptotic endpoint primitives, plus a stationary contribution if needed |

For a small phase, the truncation error before rounding is bounded by

$$
\frac{(\lvert q\rvert+\lvert b\rvert)^4}{24}.
$$

For a non-small linear phase and $k=0$, the closed form is

$$
M_0(0,b,c)=
e^{\mathrm{i}(b/2+c)}\operatorname{sinc}(b/2),
\qquad
\operatorname{sinc}(x)=\frac{\sin x}{x},\quad
\operatorname{sinc}(0)=1.
$$

In every regime, the constant phase $c$ is applied as a separate
complex rotation $e^{\mathrm{i}c}$, rather than adding it to a much
smaller variable phase and losing significant digits.

### Highly oscillatory integrals

Write the variable phase and polynomial weight as

$$
\varphi(t)=qt^2+bt,\qquad
d(t)=\varphi'(t)=2qt+b,\qquad
P(t)=t^k.
$$

Away from a stationary point, the endpoint primitive has an asymptotic
expansion

$$
F_P(t)\sim e^{\mathrm{i}\varphi(t)}
\sum_{n=0}^{\infty} f_n(t),
\qquad
f_0=\frac{P}{\mathrm{i}d},
\qquad
f_{n+1}=\frac{\mathrm{i}f_n'}{d}.
$$

Differentiating successive terms cancels the residual terms. The
implementation evaluates derivative coefficients recursively and
terminates after at most 32 terms, or earlier when the next term is
negligible.

For endpoints with $\lvert d\rvert \ge 14\sqrt{\lvert q\rvert}$ on the
same side of the stationary point, the difference of these primitives
gives the approximate integral. This avoids forming a large and
ill-conditioned completed-square phase when $\lvert b\rvert$ is much
greater than $\lvert q\rvert$.

### What happens near the stationary point?

If the stationary point is inside or near the interval, transform to

$$
t_*=-\frac{b}{2q},\qquad
u=(t-t_*)\sqrt{\lvert q\rvert},\qquad
\varphi_*=\frac{bt_*}{2}.
$$

Completing the square yields the simple normalized phase

$$
\varphi(t)=\operatorname{sgn}(q)u^2+\varphi_*.
$$

For $\lvert u\rvert<7$, use the canonical primitive

$$
P(u)=\int_0^u e^{\mathrm{i}v^2}\,\mathrm{d}v.
$$

For $|u|<0.5$ it is evaluated by an integrated origin series.
On each half-unit interval from $0.5$ to $7$, degree-23 local
polynomials approximate both components using a bounded variable
$z\in[-1,1]$. The coefficients are generated with 100-digit
arithmetic using the classical Fresnel functions. Their estimated
maximum high-precision interpolation error is below $10^{-19}$;
binary64 rounding and the coordinate transform dominate the actual
error. Moderate-phase differences of primitive values are used only
in well-conditioned completed-square coordinates; otherwise the
evaluator retains quadrature or the direct endpoint asymptotics.
This reduces trigonometric calls on ordinary nonlinear curves
and near stationary points.

For $\lvert u\rvert\ge7$, combine the endpoint primitive with the
analytic half-Gaussian:

$$
\int_0^\infty e^{\mathrm{i}\operatorname{sgn}(q)u^2}\,\mathrm{d}u
=\sqrt{\frac{\pi}{8}}\left(1+\mathrm{i}\operatorname{sgn}(q)\right).
$$

> **Numerical detail.** The stationary phase $\varphi_*$ is formed using
> a compensated product and quotient, retaining low-order phase bits
> even when its magnitude is large.

In this branch, where $\lvert b/q\rvert$ is bounded, integration by
parts gives the remaining moments. Let $E_j=e^{\mathrm{i}(qj^2+bj+c)}$
for $j=0,1$. Then

$$
\begin{aligned}
M_1 &= \frac{(E_1-E_0)/\mathrm{i}-bM_0}{2q},\\
M_2 &= \frac{(E_1-M_0)/\mathrm{i}-bM_1}{2q}.
\end{aligned}
$$

These recurrences are deliberately avoided in the nearly linear,
nonstationary branch, where division by $q$ would amplify cancellation.

## Accuracy and domain

- The generalized evaluator accepts finite inputs with
  $\lvert a\rvert\le2\times10^{15}$ and $\lvert b\rvert\le10^{15}$.
  Larger coefficients return `Error::NumericalRange`.
- The regression corpus has 1,352 independent cases at 100 decimal
  digits: 418 original cases and 934 additional cases targeting
  polynomial interval boundaries, dispatch guards, near-cancellation,
  stationary points and general moderate phases. Both scalar and
  weighted moment evaluators are checked.
- If $M_k^*$ is the reference moment and $\widehat M_k$ is the
  computed value, the tests require both

$$
\begin{aligned}
\lvert\widehat M_k-M_k^*\rvert &\le 2\times10^{-14},\\
\lvert\widehat M_k-M_k^*\rvert &\le
2\times10^{-15}+2\times10^{-12}\lvert M_k^*\rvert.
\end{aligned}
$$

The release-candidate stable-Rust run measured maximum absolute
errors of $4.96\times10^{-16}$ on the original corpus and
$1.16\times10^{-15}$ on the added corpus. These are empirical regression results, not a
proof of uniform accuracy. Relative accuracy is not meaningful at
exact zeros, and dimensional curve evaluation also involves rounding
of physical lengths, positions and curvature coefficients.

The reference file `tests/data/fresnel.csv` is generated independently
using direct high-precision integration for moderate phases and
mpmath's classical Fresnel functions and integration-by-parts
identities for large phases. To regenerate it (Python is optional
and only needed here):

```sh
python3 -m pip install mpmath
python3 scripts/generate_fresnel_reference.py
python3 scripts/generate_fresnel_fast_reference.py
python3 scripts/generate_fresnel_primitives.py
cargo fmt --all
cargo test --test fresnel -- --nocapture
```

## Performance

Run the dependency-free microbenchmark:

```sh
cargo bench --bench evaluation
```

The following **historical** optimized-build measurements record the
initial transition from fixed 16-point composite quadrature
(4 radians/panel) to the bounded evaluator, before the release-candidate
canonical polynomial optimization. Times are the median of five
batches; these are indicative, not portable performance guarantees.

| Workload | Original | Initial bounded evaluator | Approx. speedup |
| --- | ---: | ---: | ---: |
| Near-straight position | 365 ns | 70 ns | 5.2× |
| Moderate position | 1,160 ns | 520 ns | 2.2× |
| Oscillatory, no stationary point | 278,840 ns | 183 ns | 1,524× |
| Oscillatory, stationary point | 336,960 ns | 334 ns | 1,009× |
| G¹ fitting | 2,640 ns | 1,446 ns | 1.8× |

The largest speedups come from avoiding thousands of quadrature
evaluations per oscillatory integral, not from changing the tolerance.
Compared with the original implementation, the new work is bounded
independently of oscillation count over the supported domain.

See the [current release-candidate benchmarks](upstream-comparison.md#performance-comparison)
for the latest timings, including the original C++ library,
ordinary and oscillatory evaluations, fitting and large spline queries.

## Please cite the original authors

If you use this port, please cite Bertolazzi and Frego’s
[G¹ fitting with clothoids](https://doi.org/10.1002/mma.3114),
including its discussion of Fresnel integrals, and other applicable
[original papers](credits.md).
