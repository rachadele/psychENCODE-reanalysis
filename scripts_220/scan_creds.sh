#!/bin/bash
# List files under the given dirs that contain the Gemma password (value from env; never printed).
set -euo pipefail
umask 077
[ -n "${GEMMA_PASSWORD:-}" ] || { echo "GEMMA_PASSWORD not set" >&2; exit 1; }
printf '%s' "$GEMMA_PASSWORD" > /dev/shm/.pw.$$; trap 'rm -f /dev/shm/.pw.$$' EXIT
for d in "$@"; do grep -rlF -f /dev/shm/.pw.$$ "$d" 2>/dev/null || true; done
