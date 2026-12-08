#!/usr/bin/env python3
"""Build an npm staging directory with both licenses and JS/TS entrypoints."""
from pathlib import Path
import shutil
import subprocess

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parent.parent
OUT = ROOT / "dist"
subprocess.run([
    "wasm-pack", "build", "--target", "web", "--release", "--out-dir", "dist",
    "--out-name", "clothoid_wasm", "--", "--locked",
], cwd=ROOT, check=True)
for name in ("package.json", "README.md", "node.mjs", "web.mjs", "node.d.mts", "web.d.mts"):
    shutil.copyfile(ROOT / name, OUT / name)
for name in ("LICENSE", "LICENSE-UPSTREAM"):
    shutil.copyfile(REPO / name, OUT / name)
# wasm-pack creates a .gitignore that would hide files from npm pack if
# an explicit files list changed; package.json is the only publish manifest.
(OUT / ".gitignore").unlink(missing_ok=True)
print(f"npm package: {OUT}")
