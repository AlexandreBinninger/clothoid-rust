#!/usr/bin/env python3
"""Build the dependency-free WebAssembly playground. Run with --serve to try it."""
import argparse
import http.server
from pathlib import Path
import shutil
import subprocess

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--serve", action="store_true", help="serve the built files locally")
    parser.add_argument("--port", type=int, default=8000)
    args = parser.parse_args()
    target = ROOT / "target"
    subprocess.run(
        ["cargo", "build", "--release", "--locked", "--offline",
         "--target", "wasm32-unknown-unknown", "--manifest-path", str(ROOT / "Cargo.toml"),
         "--target-dir", str(target)], check=True,
    )
    dist = ROOT / "dist"
    dist.mkdir(exist_ok=True)
    for file in (ROOT / "web").iterdir():
        if file.is_file():
            shutil.copy2(file, dist / file.name)
    shutil.copy2(target / "wasm32-unknown-unknown" / "release" / "clothoid_playground.wasm",
                 dist / "clothoid.wasm")
    for name in ["LICENSE", "LICENSE-UPSTREAM"]:
        shutil.copy2(REPO / name, dist / name)
    shutil.copy2(REPO / "docs/assets/clothoid-logo.svg", dist / "clothoid-logo.svg")
    print(f"Built playground in {dist}", flush=True)
    if args.serve:
        import functools
        handler = functools.partial(http.server.SimpleHTTPRequestHandler, directory=str(dist))
        with http.server.ThreadingHTTPServer(("127.0.0.1", args.port), handler) as server:
            print(f"Open http://127.0.0.1:{args.port}/", flush=True)
            try:
                server.serve_forever()
            except KeyboardInterrupt:
                pass


if __name__ == "__main__":
    main()
