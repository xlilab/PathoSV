#!/usr/bin/env bash
# Reuse the installed 0.10.0 runtime with the published 0.10.0 source snapshot.
set -euo pipefail
umask 077
unset CDPATH PYTHONHOME PYTHONPATH PYTHONOPTIMIZE PATHOSV_ANNOTATION_DIR PATHOSV_RECURRENCE_DB
export LC_ALL=C PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
if (( $# < 2 || $# > 3 )); then
    echo 'Usage: bash verify-source-0.10.0.sh <source-checkout> <installed-bundle> [new-test-directory]' >&2
    exit 2
fi
src=$(cd -P -- "$1" && pwd)
dist=$(cd -P -- "$2" && pwd)
work=${3:-$PWD/PathoSV-source-test}
[[ $work = /* ]] || work=$PWD/$work
[[ ! -e $work && ! -L $work ]] || { echo "Choose a new test directory: $work" >&2; exit 1; }
[[ $work =~ ^[A-Za-z0-9_./+-]+$ ]] || { echo 'Use a simple path without spaces.' >&2; exit 1; }
if [[ $(<"$dist/RELEASE") != 0.10.0 || $(<"$dist/REVISION") != local-sha256-73463a57d0761e6cc9c1ae3a8effaba32d8c8b2c8db6ee6c4d5eba1f10c4f7ac ]]; then
    echo 'Use the verified 0.10.0 distribution.' >&2
    exit 1
fi
cmp "$src/REVISION" "$dist/REVISION"
cmp "$src/RELEASE" "$dist/RELEASE"
# Verify the published modules for both Git checkouts and source ZIPs.
(cd "$src" && sha256sum -c --quiet CODE.sha256)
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
export PATHOSV_RELEASE=0.10.0 PATHOSV_REVISION="$(<"$dist/REVISION")"
export PYTHONPATH="$work/app"
py=$dist/runtime/bin/python
{
    "$py" app/tools/install_resources.py "$dist"
    "$py" app/tools/check_source.py
    "$py" -m unittest discover -s self-test -p 'test_*.py'
    "$py" self-test/verify.py "$work/results"
    "$py" self-test/auto_check.py "$work/results"
} 2>&1 | tee "$work/source-test.log"
printf 'PASS PathoSV 0.10.0 source verification. Results in %s/results\n' "$work"
