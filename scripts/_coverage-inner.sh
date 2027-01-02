#!/usr/bin/env bash
#
# Runs inside the Linux container (see coverage-local.sh). Mirrors the steps in
# .github/workflows/coverage.yml.
#
set -euo pipefail

# The version of cargo-tarpaulin and the checksum of its archive are kept in coverage.yml.
workflow_value() {
  sed -n "s/^  $1: *\"\{0,1\}\([^\" ]*\).*/\1/p" .github/workflows/coverage.yml
}
TARPAULIN_VERSION="$(workflow_value TARPAULIN_VERSION)"
TARPAULIN_SHA256="$(workflow_value TARPAULIN_SHA256)"
: "${TARPAULIN_VERSION:?not found in coverage.yml}" "${TARPAULIN_SHA256:?not found in coverage.yml}"

# Installed into this volume-backed root and cached across runs, one folder per version.
TARPAULIN_ROOT="/opt/tarpaulin/${TARPAULIN_VERSION}"
export PATH="${TARPAULIN_ROOT}/bin:${PATH}"
export PYO3_PYTHON=python3

echo "==> Installing system dependencies"
apt-get update -qq
apt-get install -y -qq --no-install-recommends \
  pkg-config libssl-dev build-essential binutils python3 python3-dev \
  clang cmake git curl ca-certificates >/dev/null

export RUSTFLAGS="-C link-arg=-fuse-ld=bfd"

if ! command -v cargo-tarpaulin >/dev/null 2>&1; then
  echo "==> Installing cargo-tarpaulin ${TARPAULIN_VERSION}"
  ARCH="$(uname -m)"
  if [[ "${ARCH}" == "x86_64" ]]; then
    mkdir -p "${TARPAULIN_ROOT}/bin"
    archive="$(mktemp)"
    curl -fsSL -o "${archive}" "https://github.com/xd009642/tarpaulin/releases/download/${TARPAULIN_VERSION}/cargo-tarpaulin-x86_64-unknown-linux-musl.tar.gz"
    echo "${TARPAULIN_SHA256}  ${archive}" | sha256sum -c -
    tar xzf "${archive}" -C "${TARPAULIN_ROOT}/bin"
  else
    # No prebuilt musl binary for this arch (e.g. Apple Silicon -> arm64); build it.
    cargo install cargo-tarpaulin --version "${TARPAULIN_VERSION}" --locked --root "${TARPAULIN_ROOT}"
  fi
fi

echo "==> Building binary for CLI tests"
CARGO_BUILD_JOBS=1 cargo build --bins --no-default-features
export CARGO_BIN_EXE_kmerseek="${CARGO_TARGET_DIR}/debug/kmerseek"

echo "==> Generating coverage report"
# --no-dead-code: pyo3 (via sourmash_plugin_branchwater) is pulled in with the
# extension-module feature, so its build script omits the libpython link flags. A
# normal build links fine because --gc-sections drops the unused pyo3 FFI code, but
# tarpaulin defaults to -C link-dead-code which keeps it, leaving PyGen_Type et al.
# unresolved. --no-dead-code turns that off so coverage links like a normal build.
CARGO_BUILD_JOBS=1 cargo tarpaulin --no-dead-code --lib \
  --out Xml --output-dir coverage/ \
  --timeout 120 --skip-clean --no-default-features

echo "==> Done. Report at coverage/cobertura.xml"
