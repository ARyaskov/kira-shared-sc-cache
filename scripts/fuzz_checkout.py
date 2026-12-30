"""Run both v1 fuzz targets against this checkout, even before publication."""

import argparse
import json
from pathlib import Path
import shutil
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
TARGETS = ("organelle_read", "expr_read")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seconds", type=int, help="run instrumented cargo-fuzz per target")
    args = parser.parse_args()
    if args.seconds is not None and args.seconds < 1:
        parser.error("--seconds must be positive")
    with tempfile.TemporaryDirectory(prefix="kira-checkout-") as temp:
        directory = Path(temp) / "fuzz"
        directory.mkdir()
        for name in ("examples", "fuzz_targets"):
            shutil.copytree(ROOT / "fuzz" / name, directory / name)
        for name in ("Cargo.toml", "Cargo.lock"):
            shutil.copyfile(ROOT / "fuzz" / name, directory / name)
        with (directory / "Cargo.toml").open("a", encoding="utf-8") as manifest:
            manifest.write("\n[patch.crates-io]\nkira-shared-sc-cache = { path = ")
            manifest.write(json.dumps(str(ROOT), ensure_ascii=False) + " }\n")

        def cargo(*command, capture=False):
            return subprocess.run(
                ["cargo", *command], cwd=directory, check=True,
                stdout=subprocess.PIPE if capture else None, text=True,
            ).stdout

        # Resolve the checkout override only in the temporary workspace.
        # The committed lock continues to describe the published crate.
        graph = json.loads(cargo("metadata", "--format-version", "1", capture=True))
        sources = [Path(p["manifest_path"]).resolve() for p in graph["packages"]
                   if p["name"] == "kira-shared-sc-cache"]
        if sources != [ROOT / "Cargo.toml"]:
            raise RuntimeError(f"unexpected cache sources: {sources}")
        print(f"Checked fuzz dependency: {sources[0]}", flush=True)
        corpus = directory / "corpus"
        cargo("run", "--locked", "--example", "seeds", "--", str(corpus))
        for target in TARGETS:
            if args.seconds is None:
                cargo("run", "--locked", "--bin", target, "--", str(corpus / target), "-runs=64")
            else:
                cargo("fuzz", "run", "--fuzz-dir", str(directory), target,
                      str(corpus / target), "--", f"-max_total_time={args.seconds}")


if __name__ == "__main__":
    main()
