#!/usr/bin/env bash
set -euo pipefail
root="$(cd -- "$(dirname -- "$0")" && pwd)"
if [ "$#" -ne 3 ]; then echo 'usage: run.sh manifest.tsv out.fa threads' >&2; exit 2; fi
if [ ! -x "$root/meridian" ]; then "$root/build.sh"; fi
exec "$root/meridian" "$1" "$2" "$3" "$root/stream.py"
