#!/bin/sh
# CNATrace (cnunify) installer — downloads a prebuilt binary, no build, no root.
#
# The repository is PRIVATE until the paper is published, so a GitHub token (or
# an authenticated `gh`) is required. Collaborators:
#
#   export GH_TOKEN=ghp_yourtoken
#   curl -fsSL -H "Authorization: Bearer $GH_TOKEN" \
#        https://raw.githubusercontent.com/EBD-Sweden/CNATrace/main/install.sh | sh
#
# or, if the GitHub CLI is installed and logged in (`gh auth login`):
#
#   gh api -H 'Accept: application/vnd.github.raw' \
#     repos/EBD-Sweden/CNATrace/contents/install.sh | sh
#
# Once the repo is public, the plain one-liner works with no token:
#   curl -fsSL https://raw.githubusercontent.com/EBD-Sweden/CNATrace/main/install.sh | sh
#
# Options (environment variables):
#   CNATRACE_VERSION   tag to install (default: latest)
#   CNATRACE_INSTALL_DIR   install location (default: ~/.local/bin)
#   CNATRACE_TOKEN / GH_TOKEN / GITHUB_TOKEN   token for the private repo
#
# Installs a single self-contained binary. Only prerequisite is a reasonably
# modern Linux (glibc >= 2.31) or macOS. Nothing else — no Python, no cargo.
set -eu

REPO="EBD-Sweden/CNATrace"
BIN="cnunify"
VERSION="${CNATRACE_VERSION:-latest}"
INSTALL_DIR="${CNATRACE_INSTALL_DIR:-$HOME/.local/bin}"
TOKEN="${CNATRACE_TOKEN:-${GH_TOKEN:-${GITHUB_TOKEN:-}}}"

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
# Two flavours: dl() for plain URLs, dl_api() for GitHub API requests which must
# carry the token (and the right Accept) when the repository is private.
if have curl; then
  dl() { curl -fsSL "$1" -o "$2"; }
  dl_api() { # <url> <outfile> <accept>
    if [ -n "$TOKEN" ]; then
      curl -fsSL -H "Authorization: Bearer ${TOKEN}" -H "Accept: $3" "$1" -o "$2"
    else
      curl -fsSL -H "Accept: $3" "$1" -o "$2"
    fi
  }
elif have wget; then
  dl() { wget -qO "$2" "$1"; }
  dl_api() {
    if [ -n "$TOKEN" ]; then
      wget -q --header="Authorization: Bearer ${TOKEN}" --header="Accept: $3" -O "$2" "$1"
    else
      wget -q --header="Accept: $3" -O "$2" "$1"
    fi
  }
else err "need curl or wget to download."; fi

api_root="https://api.github.com/repos/${REPO}"
if [ -n "$TOKEN" ]; then say "Using GitHub token for private-repo access."; fi

# ── resolve the release (works for private repos with a token) ──────────────
rel_json="$(mktemp)"
trap 'rm -f "$rel_json"' EXIT INT TERM
if [ "$VERSION" = "latest" ]; then
  say "Resolving latest release…"
  rel_url="${api_root}/releases/latest"
else
  rel_url="${api_root}/releases/tags/${VERSION}"
fi
if ! dl_api "$rel_url" "$rel_json" "application/vnd.github+json"; then
  if [ -z "$TOKEN" ]; then
    err "could not read the release list.
  This repository is PRIVATE until the paper is published, so a token is required:
      export GH_TOKEN=ghp_yourtoken   # a GitHub PAT with 'repo' scope
  then re-run this installer. Ask Hao for access if you do not have a token."
  fi
  err "could not read ${rel_url} — check that the token has 'repo' scope and access to ${REPO}."
fi
if [ "$VERSION" = "latest" ]; then
  VERSION="$(sed -n 's/.*"tag_name": *"\([^"]*\)".*/\1/p' "$rel_json" | head -n1)"
  [ -n "$VERSION" ] || err "could not determine latest version. Set CNATRACE_VERSION=vX.Y.Z."
fi
say "Installing ${BIN} ${VERSION} for ${target}"

# ── download + verify + extract ─────────────────────────────────────────────
asset="${BIN}-${VERSION}-${target}.tar.gz"
base="https://github.com/${REPO}/releases/download/${VERSION}"
work="$(mktemp -d)"
trap 'rm -rf "$work"; rm -f "$rel_json"' EXIT INT TERM

# Private-repo assets cannot be fetched from the browser download URL; they must
# go through the API asset endpoint by numeric id. Pull the id out of the JSON
# without a JSON parser: strip all whitespace (asset filenames contain none) and
# split on commas, so pretty-printed and compact API responses both reduce to
# one "key":value per line. Within an asset object "id" precedes "name", and the
# nested "uploader" id comes after it — so the last id seen before the matching
# name is the asset's own id.
asset_id_of() { # <json> <asset-name>
  tr -d '[:space:]' < "$1" | tr ',' '\n' | awk -v want="\"name\":\"$2\"" '
    /^"id":[0-9]+$/ { id = substr($0, 6); next }
    $0 == want      { print id; exit }
  '
}

fetch_asset() { # <asset-name> <outfile>  → prefers the API when we have a token
  if [ -n "$TOKEN" ]; then
    _id="$(asset_id_of "$rel_json" "$1")"
    [ -n "$_id" ] || return 1
    dl_api "${api_root}/releases/assets/${_id}" "$2" "application/octet-stream"
  else
    dl "${base}/$1" "$2"
  fi
}

say "Downloading ${asset}…"
if ! fetch_asset "$asset" "${work}/${asset}"; then
  if have gh && gh auth status >/dev/null 2>&1; then
    say "Direct download failed; trying the GitHub CLI…"
    gh release download "$VERSION" --repo "$REPO" --pattern "$asset" --dir "$work" \
      || err "download failed. No prebuilt binary for '${target}' in ${VERSION}?
  Published assets for this release:
$(sed -n 's/.*"name": *"\([^"]*\.tar\.gz\)".*/    \1/p' "$rel_json" | sort -u)"
  else
    err "download failed. No prebuilt binary for '${target}' in ${VERSION}?
  Published assets for this release:
$(sed -n 's/.*"name": *"\([^"]*\.tar\.gz\)".*/    \1/p' "$rel_json" | sort -u)"
  fi
fi

# checksum (best-effort: verify if a checksums file is published)
if fetch_asset "${asset}.sha256" "${work}/${asset}.sha256" 2>/dev/null; then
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
