from __future__ import annotations

import csv
import hashlib
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "MANIFEST_SHA256.csv"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest().upper()


with MANIFEST.open("r", encoding="utf-8-sig", newline="") as handle:
    records = list(csv.DictReader(handle))

expected = {record["relative_path"]: record for record in records}
observed = {
    path.relative_to(ROOT).as_posix(): path
    for path in ROOT.rglob("*")
    if path.is_file()
    and path != MANIFEST
    and ".git" not in path.relative_to(ROOT).parts
    and "__pycache__" not in path.relative_to(ROOT).parts
}

missing = sorted(set(expected) - set(observed))
unexpected = sorted(set(observed) - set(expected))
mismatches = []
for relative_path in sorted(set(expected) & set(observed)):
    path = observed[relative_path]
    record = expected[relative_path]
    if path.stat().st_size != int(record["bytes"]) or sha256(path) != record["sha256"]:
        mismatches.append(relative_path)

if missing or unexpected or mismatches:
    raise SystemExit(
        f"Manifest verification failed: missing={len(missing)}, "
        f"unexpected={len(unexpected)}, mismatches={len(mismatches)}"
    )

print(f"Manifest verification PASS: {len(records)} files, 0 mismatches.")
