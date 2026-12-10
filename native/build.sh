#!/bin/sh
# Builds the Rust NIF and puts it where pq_nif.erl loads it from (priv/pq_nif.so). Without cargo the NIF is skipped
# with a warning: the pure-Erlang modules (the symbolic engine, the physics, the gravity field, the frames) work
# without it, and only pq_nif's functions (permanents, hafnians, boson sampling, ...) then raise nif_not_loaded.
set -e
if ! command -v cargo >/dev/null 2>&1; then
    echo "pq: cargo not found, building without the Rust NIF (pq_nif's functions will be unavailable)" >&2
    exit 0
fi
cd "$(dirname "$0")/pq_nif"
cargo build --release --locked 2>/dev/null || cargo build --release
mkdir -p ../../priv
cp target/release/libpq_nif.so ../../priv/pq_nif.so
