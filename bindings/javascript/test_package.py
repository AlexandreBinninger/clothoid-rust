#!/usr/bin/env python3
"""Pack, install in isolation, and test the real npm distribution."""
from pathlib import Path
import json
import os
import shutil
import subprocess
import tempfile
import tarfile

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parent.parent

with tempfile.TemporaryDirectory(prefix="clothoid-npm-") as tmp:
    path = Path(tmp)
    env = {**os.environ, "npm_config_cache": str(path / "cache")}
    result = subprocess.run([
        "npm", "pack", "./dist", "--json", "--pack-destination", str(path),
    ], cwd=ROOT, check=True, text=True, stdout=subprocess.PIPE, env=env)
    info = json.loads(result.stdout)[0]
    archive = path / info["filename"]
    with tarfile.open(archive) as tar:
        for name in ("LICENSE", "LICENSE-UPSTREAM"):
            assert tar.extractfile(f"package/{name}").read() == (REPO / name).read_bytes()
        for name in ("clothoid_wasm_bg.wasm", "clothoid_wasm.d.ts", "node.mjs", "web.mjs"):
            assert f"package/{name}" in tar.getnames()
    (path / "package.json").write_text('{"private":true,"type":"module"}')
    subprocess.run(["npm", "install", "--offline", "--ignore-scripts", "--no-audit", "--no-fund", str(archive)], cwd=path, check=True, env=env)
    for test in ("test.mjs", "test-web.mjs"):
        shutil.copyfile(ROOT / "tests" / test, path / test)
        subprocess.run(["node", test], cwd=path, check=True)
    shutil.copyfile(archive, ROOT / "dist" / archive.name)
    print(f"Tested archive: {archive.name} ({info['size']} bytes)")
