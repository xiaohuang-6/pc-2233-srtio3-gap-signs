#!/usr/bin/env python3
"""Generate deterministic SHA-256 manifest.json for PC-2233 repository."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
EXCLUDE = {"manifest.json", "check_output.txt"}


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    files: dict[str, str] = {}
    for p in sorted(ROOT.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(ROOT).as_posix()
        if rel.startswith(".git/") or "__pycache__/" in rel or rel.endswith((".pyc", ".pyo")):
            continue
        if rel in EXCLUDE:
            continue
        files[rel] = sha256_file(p)

    manifest = {
        "schema": "pc-manifest/1",
        "problem": "PC-2233",
        "hash_algorithm": "sha256",
        "file_count": len(files),
        "files": dict(sorted(files.items())),
    }
    (ROOT / "manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )
    print(f"MANIFEST_BUILT file_count={len(files)}")


if __name__ == "__main__":
    main()
