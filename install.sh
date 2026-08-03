#!/bin/sh
# CNATrace (cnunify) installer — downloads a prebuilt binary, no build, no root.
#
#   curl -fsSL https://raw.githubusercontent.com/EBD-Sweden/CNATrace/main/install.sh | sh
#
# Options (environment variables):
#   CNATRACE_VERSION   tag to install (default: latest)
#   CNATRACE_INSTALL_DIR   install location (default: ~/.local/bin)
#
# Installs a single self-contained binary. Only prerequisite is a reasonably
# modern Linux (glibc >= 2.31) or macOS. Nothing else — no Python, no cargo.
set -eu

REPO="EBD-Sweden/CNATrace"
BIN="cnunify"
VERSION="${CNATRACE_VERSION:-latest}"
INSTALL_DIR="${CNATRACE_INSTALL_DIR:-$HOME/.local/bin}"

say()  { printf '  %s\n' "$*"; }
err()  { printf 'error: %s\n' "$*" >&2; exit 1; }
have() { command -v "$1" >/dev/null 2>&1; }

# ── detect platform ─────────────────────────────────────────────────────────
os="$(uname -s)"
arch="$(uname -m)"
case "$os" in
  Linux)  os_tag="unknown-linux-gnu" ;;
  Darwin) os_tag="apple-darwin" ;;
  *) err "unsupported OS '$os'. CNATrace supports Linux and macOS. On Windows, use WSL2." ;;
esac
case "$arch" in
  x86_64|amd64)  arch_tag="x86_64" ;;
  aarch64|arm64) arch_tag="aarch64" ;;
  *) err "unsupported architecture '$arch'." ;;
esac
target="${arch_tag}-${os_tag}"

# ── downloader ──────────────────────────────────────────────────────────────
if have curl; then dl() { curl -fsSL "$1" -o "$2"; }
elif have wget; then dl() { wget -qO "$2" "$1"; }
else err "need curl or wget to download."; fi

# ── resolve version ─────────────────────────────────────────────────────────
if [ "$VERSION" = "latest" ]; then
  say "Resolving latest release…"
  api="https://api.github.com/repos/${REPO}/releases/latest"
  tmp_json="$(mktemp)"
  dl "$api" "$tmp_json" || err "could not reach GitHub API."
  VERSION="$(sed -n 's/.*"tag_name": *"\([^"]*\)".*/\1/p' "$tmp_json" | head -n1)"
  rm -f "$tmp_json"
  [ -n "$VERSION" ] || err "could not determine latest version. Set CNATRACE_VERSION=vX.Y.Z."
fi
say "Installing ${BIN} ${VERSION} for ${target}"

# ── download + verify + extract ─────────────────────────────────────────────
asset="${BIN}-${VERSION}-${target}.tar.gz"
base="https://github.com/${REPO}/releases/download/${VERSION}"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT INT TERM

say "Downloading ${asset}…"
dl "${base}/${asset}" "${work}/${asset}" \
  || err "download failed. This platform/version may not have a prebuilt binary yet — see ${base}"

# checksum (best-effort: verify if a checksums file is published)
if dl "${base}/${asset}.sha256" "${work}/${asset}.sha256" 2>/dev/null; then
  expected="$(awk '{print $1}' "${work}/${asset}.sha256")"
  if have sha256sum; then actual="$(sha256sum "${work}/${asset}" | awk '{print $1}')";
  elif have shasum; then actual="$(shasum -a 256 "${work}/${asset}" | awk '{print $1}')";
  else actual=""; fi
  if [ -n "$actual" ] && [ "$actual" != "$expected" ]; then
    err "checksum mismatch — refusing to install. expected $expected got $actual"
  fi
  [ -n "$actual" ] && say "Checksum verified."
else
  say "Note: no checksum file found; skipping verification."
fi

tar -xzf "${work}/${asset}" -C "$work" || err "could not extract archive."
src="$(find "$work" -type f -name "$BIN" | head -n1)"
[ -n "$src" ] || err "binary '$BIN' not found in the archive."

# ── install ─────────────────────────────────────────────────────────────────
mkdir -p "$INSTALL_DIR"
install -m 0755 "$src" "${INSTALL_DIR}/${BIN}" 2>/dev/null || { cp "$src" "${INSTALL_DIR}/${BIN}"; chmod 0755 "${INSTALL_DIR}/${BIN}"; }
say "Installed → ${INSTALL_DIR}/${BIN}"

# ── PATH check ──────────────────────────────────────────────────────────────
case ":${PATH}:" in
  *":${INSTALL_DIR}:"*) on_path=1 ;;
  *) on_path=0 ;;
esac

printf '\n'
if "${INSTALL_DIR}/${BIN}" --version >/dev/null 2>&1; then
  say "$("${INSTALL_DIR}/${BIN}" --version 2>/dev/null || echo "$BIN installed")"
fi
printf '\nDone. '
if [ "$on_path" -eq 1 ]; then
  printf 'Run:  %s --help\n' "$BIN"
else
  printf '%s is not on your PATH yet. Add this line to your ~/.bashrc or ~/.zshrc:\n\n' "$INSTALL_DIR"
  printf '    export PATH="%s:$PATH"\n\n' "$INSTALL_DIR"
  printf 'then reopen your terminal, or run it directly:  %s/%s --help\n' "$INSTALL_DIR" "$BIN"
fi
