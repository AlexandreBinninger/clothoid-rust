# Interactive playground

**[Open the browser playground](https://alexandrebinninger.github.io/clothoid-rust/)**

This is a small, interactive introduction to the geometry of
[Clothoids](https://github.com/ebertolazzi/Clothoids), the original
library by **Enrico Bertolazzi and Marco Frego**. The page runs the
native Rust **port** compiled to WebAssembly; no server computes the
geometry, and no browser data is collected by the playground.

You can play with the controls, drag orange points in the plot, or type
their coordinates. A live curvature graph shows what is happening
along the curve. The code panel gives you equivalent Rust calls (coordinates are rounded
to four decimal places for readability).

## Four experiments

| Example | What to do | What to notice |
| --- | --- | --- |
| Euler spiral | Move initial curvature and curvature rate, then change the offset | A line has zero curvature, a circle has constant curvature, and a clothoid has linearly changing curvature. |
| Endpoint fitting | Drag the two endpoints and rotate their prescribed tangents | The fitted curve reaches both poses with the requested directions (G¹). |
| Smooth spline | Drag the waypoints; try natural, clamped or periodic boundaries | The curvature graph stays continuous across segment joins (G²). Periodic mode has a separate closed-loop preset and remembers your open points. |
| Closest point | Drag the query point or click anywhere on the plot | Interior nearest points generally have a perpendicular connector; the minimum can instead be at an endpoint. |

The highlighted point in the plot corresponds to the highlighted arc
length on the curvature graph. The arrows **T** and **N** are the tangent
and left-facing normal. All coordinates use consistent length units;
the UI displays headings in degrees for convenience, while the Rust
API uses radians.

Some extreme or degenerate endpoint configurations cannot be solved by
the bounded fitting algorithms. When that happens, the playground
reports the Rust error rather than drawing a fabricated solution.

## Run locally

You need Rust and the WebAssembly target. From the repository root:

```sh
rustup target add wasm32-unknown-unknown
python3 playground/build.py --serve
```

Open [http://127.0.0.1:8000](http://127.0.0.1:8000) in your browser.
Use `--port 8037` if the default port is occupied. Stop the local
server with Ctrl+C.

To build without serving:

```sh
python3 playground/build.py
node playground/test.mjs
```

The built files are in `playground/dist/`. You may serve those files
from any ordinary static HTTP host. Python is only a build and preview
convenience, and Node is only used for the optional WASM smoke test.

## How it is implemented

- `playground/src/lib.rs` is a thin WebAssembly bridge around the
  real Rust geometry library.
- `playground/web/` contains the HTML, CSS and JavaScript renderer.
- The bridge exports scalar functions and a versioned numeric packet;
  JavaScript copies the sampled coordinates from WASM memory and draws
  SVG plots. It does not implement the solvers again.
- The separate, unpublished playground crate has a path dependency
  on the native crate. No third-party Rust or JavaScript dependencies
  are needed; the main crates.io package remains dependency-free.
- The GitHub Pages workflow rebuilds the demo from source and runs
  its WASM smoke test before deployment.

## Scientific credit

The examples are based on the original authors' library and papers.
Please cite their [original research](credits.md), not the Rust port.
See the [mathematical guides](../README.md#documentation) for more
detail. Both BSD-2-Clause license notices are included in the
WebAssembly distribution.
