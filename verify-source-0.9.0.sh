#!/usr/bin/env bash
# Reuse the installed 0.9.0 runtime with the published 0.9.0 source snapshot.
set -euo pipefail
umask 077
unset CDPATH PYTHONHOME PYTHONPATH PYTHONOPTIMIZE PATHOSV_ANNOTATION_DIR PATHOSV_RECURRENCE_DB
export LC_ALL=C PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
if (( $# < 2 || $# > 3 )); then
    echo 'Usage: bash verify-source-0.9.0.sh <source-checkout> <installed-bundle> [new-test-directory]' >&2
    exit 2
fi
src=$(cd -P -- "$1" && pwd)
dist=$(cd -P -- "$2" && pwd)
work=${3:-$PWD/PathoSV-source-test}
[[ $work = /* ]] || work=$PWD/$work
[[ ! -e $work && ! -L $work ]] || { echo "Choose a new test directory: $work" >&2; exit 1; }
[[ $work =~ ^[A-Za-z0-9_./+-]+$ ]] || { echo 'Use a simple path without spaces.' >&2; exit 1; }
if [[ $(<"$dist/RELEASE") != 0.9.0 || $(<"$dist/REVISION") != local-sha256-ea57ba35c92032109846f7b6433ff7ad04a5a439493e58588bd2137572c255bf ]]; then
    echo 'Use the verified 0.9.0 distribution.' >&2
    exit 1
fi
cmp "$src/REVISION" "$dist/REVISION"
cmp "$src/RELEASE" "$dist/RELEASE"
if [[ -e $src/.git ]]; then
    [[ $(git -C "$src" rev-parse HEAD) == 7aef3c483715ae36527711deb143720a2b405764 ]] ||
      { echo 'Expected the original 0.9.0 source commit. See INSTALL.md.' >&2; exit 1; }
fi
env -i PATH=/usr/bin:/bin LANG=C "$dist/bin/pathosv" doctor
mkdir -- "$work"
cd -P -- "$work"
work=$PWD
mkdir app self-test
# Use an isolated tree. No data files or interpreter changes in the source checkout.
cp -R "$src/src" "$src/tools" app/
cp "$src"/{pathosv.py,RELEASE,REVISION,*.sha256} app/
cp "$src"/test/*.py self-test/
ln -s "$dist/self-test/fixture" self-test/fixture
export PATH="$dist/bin:$dist/runtime/bin:$dist/manta/bin:/usr/bin:/bin"
export PATHOSV_RELEASE=0.9.0 PATHOSV_REVISION="$(<"$dist/REVISION")"
export PYTHONPATH="$work/app"
py=$dist/runtime/bin/python
{
    "$py" app/tools/install_resources.py "$dist"
    "$py" app/tools/check_source.py
    "$py" -m unittest discover -s self-test -p 'test_*.py'
    "$py" self-test/verify.py "$work/results"
} 2>&1 | tee "$work/source-test.log"
printf 'PASS PathoSV 0.9.0 source verification. Results in %s/results\n' "$work"
