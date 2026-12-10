#!/usr/bin/env bash
set -euo pipefail

if [[ "$#" != 4 ]]; then
    printf '%s\n' 'Usage: build-release.sh SOURCE_TREE BUILD_PREFIX RELEASE_ID OUTPUT_DIRECTORY' >&2
    exit 2
fi
source_tree="$(cd -- "$1" && pwd -P)"
build="$(cd -- "$2" && pwd -P)"
release_id="$3"
output="$(cd -- "$4" && pwd -P)"
revision="$(cat "$source_tree/REVISION")"
[[ "$release_id" =~ ^[0-9]+\.[0-9]+\.[0-9]+(-[a-zA-Z0-9.]+)?$ ]]
[[ "$revision" =~ ^[a-f0-9]{40}$ ]]
name="PathoSV-${release_id}-linux-x86_64"
work="$(mktemp -d "$build/pack.XXXXXXXX")"
trap 'rm -rf -- "$work"' EXIT
target="$work/$name"
mkdir -p "$target/"{app,bin,runtime}

# The annotation bundle is configured at the receiving institution.
cp -a "$source_tree/pathosv.py" "$source_tree/annotation_files.sha256" "$source_tree/src" "$target/app/"
cp -a "$source_tree/LICENSE" "$source_tree/CITATION.cff" "$source_tree/README.md" "$source_tree/deploy/portable/NOTICE.md" "$target/"
cp -a "$source_tree/deploy/portable/"{pathosv,python2} "$target/bin/"
cp -a "$build/legacy-python" "$build/manta" "$target/"
cp -a "$source_tree/deploy/linux-release.lock" "$target/"
printf '%s\n' "$release_id" > "$target/RELEASE"
printf '%s\n' "$revision" > "$target/REVISION"

"$build/runtime/bin/conda-pack" -p "$build/runtime" \
    --format tar.gz --compress-level 3 --n-threads 4 -o "$work/runtime.tar.gz"
tar -xzf "$work/runtime.tar.gz" -C "$target/runtime"
for license in "$build/Python-2.7.18/LICENSE" "$build/legacy_compile/LICENSE"; do
    if [[ -f "$license" ]]; then
        cp "$license" "$target/legacy-python/LICENSE"
        break
    fi
done
tar -C "$work" -czf "$output/$name.tar.gz.partial" "$name"
mv "$output/$name.tar.gz.partial" "$output/$name.tar.gz"
(
    cd "$output"
    sha256sum "$name.tar.gz" > "$name.tar.gz.sha256"
)
printf '%s\n' "$output/$name.tar.gz"
