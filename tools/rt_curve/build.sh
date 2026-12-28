#!/bin/bash
# format, lints, all tests, release build; copies the binary to experiments/rt_curve/NAME once
set -euo pipefail; export PATH=$HOME/.cargo/bin:$PATH; cd "$(dirname "$(realpath "$0")")/../.."; O=$HOME/Repos/uno-next/experiments/rt_curve/$1; [ ! -e "$O" ]
cargo fmt --check; cargo clippy --release --workspace -- -D warnings 2>&1 | tail -3
cargo test --release --workspace 2>&1 | grep -E "^test result|FAILED|failed|panicked|^error"
cargo build --release -p uno-ms 2>&1 | tail -1; cp target/release/uno "$O"; sha256sum "$O"
