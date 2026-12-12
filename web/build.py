"""Refresh the embedded WebAssembly after changing the C solver or trace hooks."""
import base64
import os
from pathlib import Path
import re
import subprocess
import tempfile

root = Path(__file__).resolve().parents[1]
html = root / "index.html"
with tempfile.TemporaryDirectory() as tmp:
    wasm = Path(tmp) / "solver.wasm"
    subprocess.run([
        os.environ.get("CLANG", "clang"), "--target=wasm32", "-std=c17", "-Oz",
        "-nostdlib", "-ffreestanding", "-mbulk-memory", "-Wl,--no-entry",
        "-Wl,--allow-undefined", "-Wl,--strip-all", "-Wl,--export=puzzle",
        "-Wl,--export=solutions", "-Wl,--export=run", "-Wl,-z,stack-size=524288",
        "web/solver.c", "-o", wasm,
    ], cwd=root, check=True)
    data = base64.b64encode(wasm.read_bytes()).decode()
source, count = re.subn(r"const wasm = '[^']*';", f"const wasm = '{data}';", html.read_text())
assert count == 1
html.write_text(source)
