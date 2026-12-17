#!/usr/bin/env bash
# package-binaries.sh <platform>
# Packages the nimble-built binary (always ./imago) into dist/.
set -euo pipefail

PLATFORM="${1:?Usage: $0 <platform>}"
BINARY="imago"
DIST="dist"

if [[ ! -x "./${BINARY}" ]]; then
  echo "ERROR: ./${BINARY} not found — did 'nimble build' succeed?" >&2
  exit 1
fi

mkdir -p "$DIST"
ARCHIVE="${BINARY}-${PLATFORM}.tar.gz"
tar -czf "${DIST}/${ARCHIVE}" "${BINARY}"
echo "Packaged: ${DIST}/${ARCHIVE}"
