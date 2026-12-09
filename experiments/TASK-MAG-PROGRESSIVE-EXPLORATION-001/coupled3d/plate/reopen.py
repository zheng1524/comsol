"""Reopen a solved MPH through the native COMSOL CLI and verify stored solution bytes."""
import argparse
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile

from run import invoke


def solution_parts(path):
    with ZipFile(path) as archive:
        return {
            name: hashlib.sha256(archive.read(name)).hexdigest()
            for name in sorted(archive.namelist())
            if name.startswith("solution") and name.endswith(".mphbin")
        }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", required=True, type=Path)
    parser.add_argument("model", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    model = args.model.resolve(strict=True)
    folder = args.out.resolve()
    folder.mkdir(parents=True, exist_ok=False)
    saved = folder / "reopened.mph"
    batch = args.root.resolve() / "bin" / "win64" / "comsolbatch.exe"
    code, elapsed = invoke([str(batch), "-np", "1", "-inputfile", str(model),
                            "-outputfile", str(saved), "-norun"], folder, folder/"batch.log", 180)
    if code or not saved.is_file():
        raise RuntimeError("native reopen failed; see batch.log")
    before, after = solution_parts(model), solution_parts(saved)
    record = {"input": model.name, "output": saved.name, "batch_s": elapsed,
              "solution_parts_sha256": before, "same_parts_and_bytes": bool(before) and before == after}
    (folder/"verification.json").write_text(json.dumps(record, indent=2), encoding="utf8")
    if "solutionstatic1.mphbin" not in before or not record["same_parts_and_bytes"]:
        raise RuntimeError("saved solution comparison did not pass")
    print(f"Verified {len(before)} binary solution parts after native reopen ({elapsed:.1f} s).")


if __name__ == "__main__":
    main()
