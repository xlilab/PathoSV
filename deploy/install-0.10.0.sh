#!/usr/bin/env bash
# PathoSV 0.10.0 | Local installation and acceptance test. No network or sudo.
set -euo pipefail
umask 077
export LC_ALL=C
unset TAR_OPTIONS GZIP CDPATH
name=PathoSV-0.10.0-linux-x86_64
digest=9828f3c61dab7eac8cc71c0782bd350277fb35950601a051922968e42c3065ba
revision=local-sha256-73463a57d0761e6cc9c1ae3a8effaba32d8c8b2c8db6ee6c4d5eba1f10c4f7ac

usage() {
    printf 'Usage: bash install-0.10.0.sh [bundle.tar.gz [new-install-directory]]\n'
    printf 'Default: ./%s.tar.gz into ./%s\n' "$name" "$name"
    printf 'Linux x86-64. Request the offline research bundle from lixin@sinh.ac.cn.\n'
}
fail() { printf 'PathoSV: %s\n' "$*" >&2; exit 1; }
case "${1:-}" in -h|--help) usage; exit 0 ;; esac
if (( $# > 2 )); then usage >&2; exit 2; fi
archive=${1:-./$name.tar.gz}
dest=${2:-./$name}
[[ $(uname -s) == Linux && $(uname -m) == x86_64 ]] ||
    fail 'Use a Linux x86-64 host for this bundle.'
for tool in tar gzip sha256sum flock env mkdir cp rm tee; do
    command -v "$tool" >/dev/null || fail "Missing command: $tool"
done
[[ -f $archive && -r $archive ]] ||
    fail "Missing $archive. Obtain $name.tar.gz from lixin@sinh.ac.cn. A source ZIP cannot be used."
[[ ! -e $dest && ! -L $dest ]] ||
    fail "Target exists. Choose a new directory or run the existing bin/pathosv doctor."
[[ $archive = /* ]] || archive=$PWD/$archive
[[ $dest = /* ]] || dest=$PWD/$dest
[[ $dest =~ ^[A-Za-z0-9_./+-]+$ ]] ||
    fail 'Choose a destination with simple ASCII path components and no spaces.'
printf '[1/4] Verifying the frozen Linux bundle...\n'
actual=$(sha256sum < "$archive")
[[ ${actual%% *} == "$digest" ]] ||
    fail 'SHA-256 mismatch. Check for a partial download, a different release or a source archive.'
mkdir -- "$dest" || fail "Cannot create $dest. Choose a writable parent directory."
cd -P -- "$dest"
dest=$PWD
trap 'rc=$?; if ((rc)); then printf "Installation incomplete in %s. Preserve any logs and retry in a fresh directory.\n" "$dest" >&2; fi' EXIT
[[ $dest =~ ^[A-Za-z0-9_./+-]+$ ]] || fail 'The resolved destination contains unsupported characters.'
printf '[2/4] Extracting into %s...\n' "$dest"
# Extract only the bytes that passed verification, even on shared download volumes.
cp -- "$archive" .bundle.tar.gz
printf '%s  .bundle.tar.gz\n' "$digest" | sha256sum --check --status -
tar --no-same-owner -xzf .bundle.tar.gz --strip-components=1
rm -- .bundle.tar.gz
[[ $(<RELEASE) == 0.10.0 && $(<REVISION) == "$revision" ]] || fail 'Unexpected version or revision.'
[[ -x bin/self-test ]] || fail 'Choose a filesystem that permits executable files.'
printf '[3/4] Initializing runtime, checking dependencies and running synthetic FASTQ/BAM tests...\n'
if ! env -i PATH=/usr/bin:/bin LANG=C ./bin/self-test 2>&1 | tee install.log; then
    fail "Self-test failed. Inspect $dest/install.log."
fi
printf '[4/4] Verifying reports and installed runtime...\n'
for input in from_fastq from_bam; do
    for result in run.json PathoSV_clinical_review.html; do
        [[ -s PathoSV-offline-test/$input/$result ]] || fail "Missing $input/$result."
    done
done
env -i PATH=/usr/bin:/bin LANG=C ./bin/pathosv doctor >>install.log 2>&1 ||
    fail "Final check failed. Inspect $dest/install.log."
printf 'PASS PathoSV 0.10.0 installed in %s\n' "$dest"
printf 'Preview: %s/PathoSV-offline-test/from_fastq/PathoSV_clinical_review.html\n' "$dest"
printf 'List tissues: %q/bin/pathosv tissues\n' "$dest"
printf 'Real samples require a matching full GRCh38 reference. See START_HERE.md.\n'
