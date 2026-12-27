#!/bin/sh
# The checks of P. Bozhilov's papers in PQCF's container (image pqcf-dev), without network, on a copy of the source. The build
# makes the Rust library, in which the integrals and formulas are computed.
#   docker build -t pqcf-dev . && sh comparison/bozhilov/run.sh [ID ...] > out.txt
set -eu
cd "$(dirname "$0")/../.."
docker run --rm --network none --cpus "${CPUS:-6}" --memory "${MEMORY:-4g}" -e IDS="$*" -v "$PWD":/src:ro "${PQCF_IMAGE:-pqcf-dev}" sh -c '
  mkdir /w && cd /src && tar --exclude=./_build --exclude=./.git --exclude=./native/pq_nif/target -cf - . | (cd /w && tar xf -) && cd /w &&
  { rebar3 compile && ls priv/pq_nif.so; } >/tmp/build.log 2>&1 || { cat /tmp/build.log >&2; exit 1; }
  escript comparison/bozhilov/check.escript $IDS'
