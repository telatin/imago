#!/usr/bin/env bash
# package-binaries.sh <platform>
# Copies the built binary into dist/ as a tar.gz archive.
set -euo pipefail

PLATFORM="${1:?Usage: $0 <platform>}"
BINARY="imago"
DIST="dist"

mkdir -p "$DIST"

ARCHIVE="${BINARY}-${PLATFORM}.tar.gz"
tar -czf "${DIST}/${ARCHIVE}" -C . "${BINARY}" 2>/dev/null || \
  tar -czf "${DIST}/${ARCHIVE}" -C bin "${BINARY}"

echo "Packaged: ${DIST}/${ARCHIVE}"
