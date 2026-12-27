#!/bin/sh
# The check of arXiv:1712.04816 in PQCF's container (image pqcf-dev), without network, on a copy of the source:
#   docker build -t pqcf-dev . && sh comparison/hhl/run.sh > hhl.txt
set -eu
cd "$(dirname "$0")/../.."
docker run --rm --network none --cpus "${CPUS:-6}" --memory "${MEMORY:-4g}" -v "$PWD":/src:ro "${PQCF_IMAGE:-pqcf-dev}" sh -c '
  mkdir /w && cd /src && tar --exclude=./_build --exclude=./.git -cf - . | (cd /w && tar xf -) && cd /w &&
  rebar3 compile >/tmp/build.log 2>&1 || { cat /tmp/build.log >&2; exit 1; }
  escript comparison/hhl/hhl.escript'
