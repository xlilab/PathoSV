"""Validate the source release without reading a patient sample."""
from pathlib import Path
import hashlib
import json
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import pathosv
from src import locus, recurrence

if recurrence.EXTENDED:
    raise SystemExit("Unset PATHOSV_RECURRENCE_DB to verify the public source profile")
pathosv.validate_annotation_assets(pathosv.annotation_paths())
recurrence.collect([], recurrence.DEFAULT)
locus.verify()
for line in (ROOT / "RESOURCES.sha256").read_text().splitlines():
    expected, name = line.split("  ", 1)
    with (ROOT / name).open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != expected:
            raise SystemExit(f"Checksum mismatch: {name}")
print("Verified reference tables and resource digests", recurrence.VERSION)
