#!/usr/bin/env bash
# usage: run.sh <genome.fna> <out.gff3> <threads>
set -euo pipefail
DIR="$(cd "$(dirname "$0")" && pwd)"
if [ ! -x "$DIR/frametrail" ]; then
  bash "$DIR/build.sh" >&2
fi
exec "$DIR/frametrail" "$1" "$2" "${3:-8}"
