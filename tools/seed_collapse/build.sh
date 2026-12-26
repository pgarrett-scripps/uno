#!/bin/bash
set -euo pipefail; export PATH=$HOME/.cargo/bin:$PATH; cd "$(dirname "$(realpath "$0")")/../.."; O=$HOME/Repos/uno-next/experiments/seed_collapse
cargo test --release --workspace 2>&1 | grep -E "^test result|FAILED|^error" ; [ "${PIPESTATUS[0]}" = 0 ]
cargo build --release -p uno-ms 2>&1 | tail -2; [ ! -e "$O/uno_diag" ] && cp target/release/uno "$O/uno_diag"; sha256sum "$O/uno_diag"
