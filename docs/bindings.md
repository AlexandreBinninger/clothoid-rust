# One library, three languages

The core is the same dependency-free native Rust port of the original
**Clothoids** library by **Enrico Bertolazzi and Marco Frego**. The bindings
expose the same mathematical engine, with idiomatic names and types in each
language; they do not reimplement the algorithms. The Rust API remains the
most comprehensive one. Bindings pin the released Rust core version so that
source distributions can rebuild independently of a Git checkout. For local
experiments against unreleased core changes, temporarily use a path dependency
in `bindings/shared/Cargo.toml`.

| Language | Distribution | Interface |
| --- | --- | --- |
| Rust | [crates.io](https://crates.io/crates/clothoid-rust) | [Rust docs](https://docs.rs/clothoid-rust) |
| Python | [PyPI](https://pypi.org/project/clothoid-rust/) | [Examples and API](../bindings/python/README.md) |
| JavaScript / TypeScript | [npm](https://www.npmjs.com/package/clothoid-rust) | [Examples and API](../bindings/javascript/README.md) |

The [interactive playground](https://alexandrebinninger.github.io/clothoid-rust/)
uses the Rust engine too. For the mathematics, start with [numerics](numerics.md)
and [interpolation](interpolation.md). Both bindings include the original
and port BSD-2-Clause licenses. Please cite the [original research](credits.md),
not this port.

## Build and test locally

From the repo root, with Rust installed and Python 3.10 or later:

```sh
cd bindings/python
python3 -m venv .venv
source .venv/bin/activate  # Windows: .venv\Scripts\activate
pip install maturin
maturin develop --release --locked
python -m unittest discover -s tests -v
```

For distributable artifacts, use `maturin build --release --locked --out dist`
and `maturin sdist --out dist` inside `bindings/python`.
The ABI3 wheels target regular CPython 3.10+ without compiling separately for
all Python minor versions; NumPy and plotting libraries are optional.

For JavaScript, install [wasm-pack](https://drager.github.io/wasm-pack/) and
Node.js (use Node 24 for the test tooling). At the repo root:

```sh
rustup target add wasm32-unknown-unknown
python3 bindings/javascript/build.py
python3 bindings/javascript/test_package.py
```

The `dist` directory contains the npm staging package and tested `.tgz`.
The Node entrypoint loads the compiled WebAssembly locally; browser users
initialize explicitly. No native Node addon or platform-specific npm binaries
are needed. The package ships generated TypeScript declarations.

## Publishing new versions

The [Rust release guide](release.md) covers the native package.
The Python workflow builds native wheels for Linux (x86_64 and ARM64),
macOS (Intel and Apple Silicon), and Windows x64 plus a source distribution.
Every wheel is installed and tested before publication. The JavaScript workflow
packs and installs the actual npm archive, then tests the Node and web APIs.
Registry publication never happens on a pull request or an ordinary push.

To publish Python, configure a [PyPI trusted publisher](https://docs.pypi.org/trusted-publishers/creating-a-project-through-oidc/)
for `AlexandreBinninger/clothoid-rust`, workflow `python.yml`, environment
`pypi`. Dispatch the **Python wheels** workflow on `main` with `publish=true`.

For the initial npm upload, a maintainer authenticates with `npm login`,
then publishes the tested archive (`npm publish path/to/archive.tgz --access public`).
After first publication, configure [npm trusted publishing](https://docs.npmjs.com/trusted-publishers/)
with workflow `javascript.yml`, environment `npm`, and allow direct publishing.
Dispatch the JavaScript workflow with `publish=true` for future versions.
Keep package versions synchronized intentionally; never overwrite an already
published release. No registry tokens belong in the repository.
