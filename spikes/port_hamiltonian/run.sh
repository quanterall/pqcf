#!/bin/sh
# The experiments of report.md (image pqcf-dev, about two minutes) and the Lean certificate (image lean-check).
#   sh spikes/port_hamiltonian/run.sh
set -e
cd "$(dirname "$0")/../.."
docker run --rm --network none --memory=4g --memory-swap=4g --cpus=12 -v "$PWD":/src:ro pqcf-dev sh -c '
  mkdir /w && cd /src && tar --exclude=./_build --exclude=./.git -cf - . | (cd /w && tar xf -) && cd /w &&
  rebar3 compile >/dev/null && mkdir eb && erlc -o eb spikes/port_hamiltonian/*.erl || exit 1
  for p in exact a b stuck; do
    erl -noshell +S 6 -pa _build/default/lib/*/ebin -pa eb \
      -eval "{ok,_}=application:ensure_all_started(pq), ph_run:main($p), halt()." > $p.log 2>&1 || touch failed &
  done; wait; for p in momentum_a momentum_b; do
    erl -noshell +S 6 -pa _build/default/lib/*/ebin -pa eb \
      -eval "{ok,_}=application:ensure_all_started(pq), ph_run:main($p), halt()." > $p.log 2>&1 || touch failed &
  done; wait; cat exact.log a.log b.log stuck.log momentum_a.log momentum_b.log; test ! -e failed'
(echo "import Mathlib"; cat spikes/port_hamiltonian/port_hamiltonian.lean
 for t in energy_law saddle_gradient saddle_solution saddle_limit saddle_not_min; do echo "#print axioms pqcf_ph_$t"; done) |
  docker run --rm -i --network none --memory=8g --memory-swap=8g -w /env lean-check sh -c 'cat > /tmp/T.lean && lake env lean /tmp/T.lean'
