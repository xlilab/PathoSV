"""Build the PathoSV GRCh38 GIAB index from five pinned public tracks."""
from array import array
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import gzip
import hashlib
import json
import shutil
import sys
import urllib.request
import zlib

ROOT = Path(__file__).resolve().parents[1]
META = json.loads((ROOT / "src/giab33.json").read_text())
DEST = ROOT / "src/giab33.bin"


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def encode(track, chromosomes, output):
    blocks = {c: array("I") for c in chromosomes}
    with gzip.open(track, "rt") as inp:
        for line in inp:
            chrom, start, end = line.split()[:3]
            if chrom not in blocks:
                continue
            a, z = int(start), int(end)
            bounds = blocks[chrom]
            if not 0 <= a < z or (bounds and a < bounds[-2]):
                raise ValueError(f"Unexpected interval in {track.name}")
            if bounds and a <= bounds[-1]:
                bounds[-1] = max(bounds[-1], z)
            else:
                bounds.extend((a, z))
    for chrom in chromosomes:
        data = array("I")
        previous = 0
        for coord in blocks[chrom]:
            data.append(coord - previous)
            previous = coord
        if sys.byteorder != "little":
            data.byteswap()
        output.write(zlib.compress(data.tobytes(), 4))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tracks", type=Path, help="Directory of five .bed.gz files for offline use")
    parser.add_argument("--from-bundle", type=Path, help="Directory containing the unpacked app/ folder")
    args = parser.parse_args()
    if DEST.exists():
        if digest(DEST) != META["sha256"]:
            raise ValueError(f"Move the incompatible index away before retrying: {DEST}")
        print("GIAB index verified")
        return
    ordered = sorted(META["blocks"], key=lambda key: META["blocks"][key][0])
    with TemporaryDirectory(dir=DEST.parent) as work:
        target = Path(work) / "giab33.bin"
        if args.from_bundle:
            shutil.copyfile(args.from_bundle / "app/src/giab33.bin", target)
        else:
            with target.open("wb") as out:
                for label in ("SD", "lowmap", "repeat", "other", "union"):
                    entry = META["files"][label]
                    track = (args.tracks or Path(work)) / Path(entry["path"]).name
                    if not args.tracks:
                        with urllib.request.urlopen(META["source"] + entry["path"], timeout=120) as inp:
                            with track.open("wb") as handle:
                                shutil.copyfileobj(inp, handle)
                    if digest(track) != entry["sha256"]:
                        raise ValueError(f"Wrong GIAB track: {track.name}")
                    chromosomes = [key.split("/")[0] for key in ordered if key.endswith("/" + label)]
                    encode(track, chromosomes, out)
        if digest(target) != META["sha256"]:
            raise ValueError("Index digest mismatch. Check zlib version or use --from-bundle.")
        target.replace(DEST)
    print("GIAB index verified", META["sha256"])


if __name__ == "__main__":
    main()
