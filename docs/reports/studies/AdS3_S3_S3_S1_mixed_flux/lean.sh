#!/bin/sh
# Checks mixed_flux.lean in the container of erlang-lean4 (image lean-check, see examples/lean/REPRODUCE.md) and writes lean.txt:
#   LEAN_CHECK_SRC=../erlang-lean4 sh docs/reports/studies/AdS3_S3_S3_S1_mixed_flux/lean.sh
set -eu
HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "$HERE/../../../.." && pwd)
LEAN_CHECK_SRC=$(cd "${LEAN_CHECK_SRC:-$ROOT/../erlang-lean4}" && pwd); export LEAN_CHECK_SRC
T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
mkdir "$T/certificates"; chmod 755 "$T"
cp "$ROOT/examples/lean/certify_all.sh" "$T/"; cp "$HERE/mixed_flux.lean" "$T/certificates/"
sh "$T/certify_all.sh" mixed_flux.lean | tee "$HERE/lean.txt"
