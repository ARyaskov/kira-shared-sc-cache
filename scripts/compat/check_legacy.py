"""Exercise both directions of the transition with the published 0.2.1 crate."""
import json
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[2]
with tempfile.TemporaryDirectory(prefix="kira-old-reader-") as tmp:
    sandbox = Path(tmp)
    (sandbox / "Cargo.toml").write_text(
        f"""[workspace]
[package]
name = "cache-interop"
version = "0.0.0"
edition = "2024"
publish = false

[dependencies]
old = {{ package = "kira-shared-sc-cache", version = "=0.2.1" }}
current = {{ package = "kira-shared-sc-cache", path = {json.dumps(str(ROOT))} }}
""", encoding="utf-8")
    (sandbox / "src").mkdir()
    (sandbox / "src/main.rs").write_bytes(Path(__file__).with_name("legacy.rs").read_bytes())
    subprocess.run(["cargo", "run", "--offline", "--quiet"], cwd=sandbox, check=True)
