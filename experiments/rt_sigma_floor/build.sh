#!/bin/bash
# Test, build, and freeze the binary so later edits cannot change a running arm.
set -eu
H=$(cd "$(dirname "$0")" && pwd); cd "$H/../.."
export CARGO_BUILD_JOBS=${AJS_CPU:-8}
cargo test --release -p uno-ms-core
cargo build --release --bin uno
cp target/release/uno "$H/out/uno"; sha256sum "$H/out/uno"
