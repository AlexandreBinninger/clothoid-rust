# Clothoids in JavaScript / TypeScript

WebAssembly bindings to **clothoid-rust**, an independent BSD-2-Clause Rust port of the original [Clothoids](https://github.com/ebertolazzi/Clothoids) C++ library by **Enrico Bertolazzi and Marco Frego**. All geometry runs in Rust compiled to WebAssembly. This is not an official distribution of the C++ project.

## Quick start

Install from [npm](https://www.npmjs.com/package/clothoid-rust):

```sh
npm install clothoid-rust
```

### Node.js (ES modules)

```js
import { Curve } from 'clothoid-rust';

const curve = new Curve(0, 0, 0, 0, 0.1, 5);
const mid = curve.sample(2.5);
console.log(mid.x, mid.y, mid.heading, mid.curvature);
mid.free();
curve.free();
```

### Browser / bundler

```js
import init, { Curve } from 'clothoid-rust/web';
await init(); // load the packaged WASM once

const fit = Curve.fitG1(new Float64Array([0, 0, 0]), new Float64Array([5, 2, 0.5]));
console.log(fit.length);
const samples = fit.sampleMany(new Float64Array([0, fit.length / 2, fit.length]));
console.log(samples); // flattened x, y, heading, curvature rows
fit.free();
```

For a browser without a JavaScript bundler, serve the contents of the package directory (including the `.wasm` file) over HTTP and import `./web.mjs`. With a bundler, if its asset handling requires an explicit URL or bytes, pass that to `init`. On Node.js the default package export loads the sibling WASM file automatically. This initial package is ESM, not a native addon; CommonJS callers can use dynamic `import()`. TypeScript declarations are bundled.

## Example: smooth spline

```js
const xy = new Float64Array([0, 0, 2, 1, 4, 0, 6, 1]);
const spline = Curve.spline(xy);
const q = spline.project(2, 2);
console.log(q.s, q.x, q.y, q.distance);
q.free();
spline.free();
```

## API at a glance

| Operation | Meaning |
| --- | --- |
| `new Curve(x, y, heading, k0, dk, length)` | Clothoid, circle (`dk=0`), or line (`k0=dk=0`) |
| `Curve.fitG1(start, end)` | Each pose is `[x, y, heading]` |
| `Curve.fitG2(start, end)` | Each state is `[x, y, heading, curvature]` |
| `Curve.spline(xy)` | Natural G2 spline through flattened `(x, y)` pairs |
| `Curve.splineClamped(xy, h0, h1)` | Prescribe endpoint headings |
| `Curve.splinePeriodic(xy)` | Close a G2 spline |
| `curve.length`, `curve.sample(s)` | Length and named sample fields |
| `curve.sampleMany(parameters)` | Flat `Float64Array`, four numbers per sample: x, y, heading, curvature |
| `curve.offsetPosition(s, d)` | Offset point at **base** arc length; positive distance is left |
| `curve.project(x, y)` | Closest point (`s`, `x`, `y`, `distance`, `lateral`) |
| `curve.bounds()` | Tight bounds (`min_x`, `min_y`, `max_x`, `max_y`) |
| `curve.segments()` | Flat array with six numbers per segment: x, y, heading, k0, dk, length |
| `curve.waypointParameters()` | Base arc lengths at spline waypoints |
| `fresnel(a, b, c)` | Integral over [0, 1] of cosine and sine of `a*t²/2 + b*t + c` |

Array arguments and results use `Float64Array`. Returned arrays are regular JS-owned typed arrays; `Curve`, `Sample`, `Projection`, and `Bounds` wrap WASM allocations and have `free()` methods. Call them when done in memory-sensitive code. All angles are radians, the parameter domain is `[0, curve.length]`, and invalid inputs or solver failures throw an `Error`. The first binding covers common operations rather than the entire Rust API.

[Interactive playground](https://alexandrebinninger.github.io/clothoid-rust/) · [Rust documentation](https://docs.rs/clothoid-rust) · [Numerical conventions](https://github.com/AlexandreBinninger/clothoid-rust/blob/main/docs/release.md)

## Scientific credit

Please cite **the original researchers and their papers** when using these algorithms in research, not this port:

- Bertolazzi & Frego, [G¹ fitting with clothoids](https://doi.org/10.1002/mma.3114).
- Bertolazzi & Frego, [On the G² Hermite interpolation problem with clothoids](https://doi.org/10.1016/j.cam.2018.03.029).
- Bertolazzi & Frego, [Interpolating clothoid splines with curvature continuity](https://doi.org/10.1002/mma.4700).
- Frego & Bertolazzi, [Point-Clothoid Distance and Projection Computation](https://doi.org/10.1137/18M1200439).

[Full acknowledgements and bibliography](https://github.com/AlexandreBinninger/clothoid-rust/blob/main/docs/credits.md). Both BSD-2-Clause license notices are included in the distribution.
