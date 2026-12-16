"""Stage pinned resources from a verified local PathoSV 0.10.0 bundle."""
from pathlib import Path
import argparse
import hashlib
import shutil
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bundle", type=Path, help="Unpacked Linux distribution directory")
    bundle = parser.parse_args().bundle.resolve()
    if (bundle / "RELEASE").read_text().strip() != "0.10.0":
        raise SystemExit("Expected the PathoSV 0.10.0 bundle.")
    entries = (ROOT / "RESOURCE_MAP.sha256").read_text().splitlines()
    with TemporaryDirectory(dir=ROOT) as tmp:
        pending = []
        for row in entries:
            expected, name = row.split("  ", 1)
            src = bundle / "app" / name
            dst = ROOT / name
            if not dst.resolve().is_relative_to(ROOT) or not src.resolve().is_relative_to(bundle / "app"):
                raise SystemExit("Unexpected resource path")
            if dst.exists():
                if digest(dst) != expected:
                    raise SystemExit(f"Existing file differs, leaving it in place: {name}")
                continue
            staged = Path(tmp) / name
            staged.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(src, staged)
            if digest(staged) != expected:
                raise SystemExit(f"Resource mismatch: {name}")
            pending.append((staged, dst))
        for staged, dst in pending:
            dst.parent.mkdir(parents=True, exist_ok=True)
            staged.rename(dst)
    print(f"Verified {len(entries)} resources for PathoSV 0.10.0")


if __name__ == "__main__":
    main()
