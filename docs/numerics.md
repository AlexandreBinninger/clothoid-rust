# Generalized Fresnel numerical method

This chapter describes the numerical implementation in the native Rust
port of [Clothoids](https://github.com/ebertolazzi/Clothoids), the original
library and mathematical work of **Enrico Bertolazzi and Marco Frego**.
We credit their research on clothoids and generalized Fresnel evaluation
as the foundation of this port; the particular numerical regimes below
are Rust-native adaptations.

The public API evaluates the complex integral

    M_k(a,b,c) = integral from 0 to 1 of t^k exp(i*(a*t^2/2 + b*t + c)) dt

for k = 0, 1, 2. Its real and imaginary components are exposed as
`FresnelPair { cos, sin }`; the position-only path computes just M_0.
Internally, q = a/2 is used as the coefficient of t^2. The convention
matches the [upstream generalized Fresnel API](https://ebertolazzi.github.io/Clothoids/doxygen/html/namespace_g2lib.html).

## Regimes

1. **Small phase** (|q| + |b| ≤ 10^-4): integrate the cubic Taylor polynomial
   of exp(i*(q*t^2+b*t)) exactly, including each moment. Its truncation error
   before rounding is bounded by (|q|+|b|)^4/24.
2. **Linear phase**: when q = 0, the position-only evaluator uses the
   closed form exp(i*b/2)*sinc(b/2) outside the small-phase regime.
3. **Moderate phase**: use Gauss–Legendre rules of order 8, 12 or 16. The
   maximum absolute phase derivative D = max(|b|, |2q+b|) controls the
   choice of order and panel count. D ≤ 128 uses at most 11 panels.
4. **Oscillatory phase**: when D > 128, use asymptotic endpoint primitives
   and the stationary-point contribution if necessary.

The constant phase c is applied as a separate complex rotation to avoid
losing the smaller variable phase when c is large.

### Oscillatory regime

Let phi(t) = q*t^2+b*t, d = phi'(t) = 2q*t+b, and P(t) = t^k.
An endpoint primitive of P(t)*exp(i*phi(t)) has the asymptotic expansion

    exp(i*phi(t)) * [f_0(t) + f_1(t) + ...]
    f_0 = P/(i*d)
    f_(n+1) = i*f_n'/d

Differentiating this expansion cancels successive residual terms. The
implementation evaluates the derivative coefficients recursively and
terminates after at most 32 terms, or earlier when the next term is
negligible. For endpoints with |d| ≥ 14*sqrt(|q|) on the same side of a
stationary point, the difference of these primitives gives the whole
integral. This avoids forming a large and ill-conditioned completed-square
phase when |b| is much greater than |q|.

If the stationary point is inside or near the interval, set
t0 = -b/(2q), u = (t-t0)*sqrt(|q|), and phi0 = b*t0/2. Then

    phi(t) = sign(q)*u^2 + phi0

For |u| < 7, integrate the bounded normalized phase by quadrature; for
|u| ≥ 7, use the endpoint primitive plus the analytic half-Gaussian:

    integral from 0 to infinity of exp(i*sign(q)*u^2) du
        = sqrt(pi/8)*(1 + i*sign(q))

Form phi0 using a compensated product and quotient: even at large phase
magnitudes, low-order phase bits are retained. Moments 1 and 2 in this
branch are computed with integration-by-parts identities (where |b/q|
is bounded):

    M_1 = ((E_1-E_0)/i - b*M_0)/(2q)
    M_2 = ((E_1-M_0)/i - b*M_1)/(2q)

Here E_0 and E_1 are the complex phases at the endpoints, including c.
These recurrences are deliberately not used in the nearly linear,
nonstationary branch, where dividing by q would amplify cancellation.

## Accuracy and domain

- The generalized evaluator accepts finite inputs with |a| ≤ 2e15 and
  |b| ≤ 1e15. Larger coefficients return `Error::NumericalRange`.
- The regression corpus has 418 independent cases at 100 decimal digits,
  including both curvature signs, zero and near-zero coefficients,
  numerical regime boundaries, stationary points, and extreme phases.
- Each moment and the position-only evaluator is checked against a
  2e-14 absolute complex-error limit and a mixed error limit of
  2e-15 + 2e-12*|reference|. On the tested local toolchain, the worst
  observed absolute error was 9.66e-16; the worst relative error of the
  moments with magnitude greater than 1e-14 was 8.56e-14.
- These are empirical regression limits, not a proof of uniform accuracy
  for every supported input. Relative accuracy is not meaningful at
  exact zeros, and dimensional curve evaluation also includes the rounding
  of physical lengths, positions and curvature coefficients.

The reference file `tests/data/fresnel.csv` is generated independently
using direct high-precision integration for moderate phases and mpmath's
classical Fresnel functions and integration-by-parts identities for
large phases. To regenerate it (Python is optional and only needed here):

```sh
python3 -m pip install mpmath
python3 scripts/generate_fresnel_reference.py
cargo test --test fresnel -- --nocapture
```

## Performance

Run the dependency-free microbenchmark:

```sh
cargo bench --bench evaluation
```

The following local, optimized-build measurements compare the original
fixed 16-point composite quadrature (4 radians/panel) against the new
implementation, using the same benchmark. Times are the median of five
batches; these are indicative, not portable performance guarantees.

| Workload | Original | New | Approx. speedup |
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

The benchmark measures Rust-native curve evaluation and fitting; it is
not a comparison with the upstream C++ library. See the separate
[upstream comparison](upstream-comparison.md) for those results.

## Please cite the original authors

If you use this port, please cite Bertolazzi and Frego’s
[G¹ fitting with clothoids](https://doi.org/10.1002/mma.3114),
including its discussion of Fresnel integrals, and other applicable
[original papers](credits.md).
