#!/bin/bash
# usage: run.sh <reads.bam> <ref.fa> <out.vcf> <threads>
set -euo pipefail
if [ "$#" -lt 3 ]; then
  echo "usage: run.sh <reads.bam> <ref.fa> <out.vcf> <threads>" >&2
  exit 2
fi
DIR="$(cd "$(dirname "$0")" && pwd)"
if [ ! -x "$DIR/bin/hapsieve" ]; then
  bash "$DIR/build.sh" 1>&2
fi
exec "$DIR/bin/hapsieve" "$1" "$2" "$3" "${4:-8}"
