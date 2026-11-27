#!/bin/sh
# Build a portable cnatrace release tarball.
#
# Compiles inside an old-glibc base image (Debian bullseye, glibc 2.31) so the
# resulting binary runs on essentially every currently-supported Linux — HPC
# clusters (RHEL/Rocky 9), Ubuntu 20.04+, Debian 11+ — not just the newer glibc
# on the dev host. This works because htslib / HDF5 / bz2 / lzma / zlib are
# already statically linked (see `ldd target/release/cnatrace` — only glibc is
# dynamic).
#
# Usage:  scripts/build-release.sh [VERSION]
#   VERSION defaults to vX.Y.Z from Cargo.toml.
# Output: dist/cnatrace-<VERSION>-<target>.tar.gz  (+ .sha256)
# Requires: Docker.
set -eu

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"

VERSION="${1:-v$(grep -m1 '^version' Cargo.toml | sed 's/.*"\(.*\)".*/\1/')}"

arch="$(uname -m)"
case "$arch" in
  x86_64|amd64)  target="x86_64-unknown-linux-gnu" ;;
  aarch64|arm64) target="aarch64-unknown-linux-gnu" ;;
  *) echo "unsupported arch: $arch" >&2; exit 1 ;;
esac

command -v docker >/dev/null 2>&1 || { echo "error: Docker is required." >&2; exit 1; }

IMAGE="rust:1-bullseye"           # Debian 11 = glibc 2.31
NAME="cnatrace-${VERSION}-${target}"
OUT="$ROOT/dist"
BUILD="$OUT/_build"               # separate target dir so we don't clobber ./target
mkdir -p "$OUT"

echo "==> Building $NAME on $IMAGE (glibc 2.31)"
# The container runs as root (needs it for apt); pass the host uid/gid so we can
# hand the build outputs back afterwards instead of leaving root-owned files.
docker run --rm -v "$ROOT:/src" -w /src \
  -e HUID="$(id -u)" -e HGID="$(id -g)" "$IMAGE" sh -eu -c '
  apt-get update -qq
  DEBIAN_FRONTEND=noninteractive apt-get install -y -qq \
      clang libclang-dev libbz2-dev liblzma-dev zlib1g-dev curl >/dev/null
  # HDF5 needs CMake >= 3.26; bullseye apt only has 3.18, so fetch a static one.
  CMV=3.30.5; A="$(uname -m)"
  curl -fsSL "https://github.com/Kitware/CMake/releases/download/v${CMV}/cmake-${CMV}-linux-${A}.tar.gz" | tar xz -C /opt
  export PATH="/opt/cmake-${CMV}-linux-${A}/bin:$PATH"
  cmake --version | head -1
  cargo build --release --locked --target-dir /src/dist/_build
  strip /src/dist/_build/release/cnatrace
  chown -R "$HUID:$HGID" /src/dist    # so the host user owns the artifacts
'

bin="$BUILD/release/cnatrace"
[ -f "$bin" ] || { echo "error: build did not produce $bin" >&2; exit 1; }

echo "==> Packaging"
stage="$(mktemp -d)"
cp "$bin" "$stage/cnatrace"
[ -f README.md ] && cp README.md "$stage/" || true
for l in LICENSE LICENSE.txt LICENSE.md COPYING; do [ -f "$l" ] && cp "$l" "$stage/"; done
( cd "$stage" && tar -czf "$OUT/$NAME.tar.gz" ./* )
rm -rf "$stage"

( cd "$OUT"
  if command -v sha256sum >/dev/null 2>&1; then sha256sum "$NAME.tar.gz";
  else shasum -a 256 "$NAME.tar.gz"; fi > "$NAME.tar.gz.sha256"
)

echo "==> Done"
echo "    $OUT/$NAME.tar.gz"
cat "$OUT/$NAME.tar.gz.sha256"
echo
echo "    glibc requirement of the built binary:"
docker run --rm -v "$OUT:/o" "$IMAGE" sh -c \
  'objdump -T /o/_build/release/cnatrace 2>/dev/null | grep -oE "GLIBC_[0-9.]+" | sort -V | tail -1' \
  2>/dev/null || true
