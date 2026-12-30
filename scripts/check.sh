#!/usr/bin/env bash
# Everything to pass before a commit: format, lints, tests, documentation.
set -euo pipefail
cd "$(dirname "$0")/.."
cargo fmt --check
cargo clippy --all-targets -- -D warnings
cargo test
# Rounding differs in release builds. The stored systems must not.
cargo test --release --lib generated_systems
RUSTDOCFLAGS="-D warnings" cargo doc --no-deps
# The JavaScript bindings, where the target is installed.
if rustup target list --installed 2>/dev/null | grep -q wasm32-unknown-unknown; then
    cargo clippy --target wasm32-unknown-unknown --features wasm -- -D warnings
else
    echo "skipped the wasm build: rustup target add wasm32-unknown-unknown"
fi
