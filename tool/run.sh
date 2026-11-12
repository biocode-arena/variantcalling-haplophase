#!/usr/bin/env bash
# Usage: run.sh <reads.bam> <ref.fa> <out.vcf> <threads>
set -uo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
if [ "$#" -lt 4 ]; then
  echo "usage: $0 <reads.bam> <ref.fa> <out.vcf> <threads>" >&2
  exit 1
fi
if [ ! -x "$HERE/bin/vc" ]; then
  bash "$HERE/build.sh" >&2 || exit 1
fi
if "$HERE/bin/vc" "$1" "$2" "$3" "$4"; then
  exit 0
fi
# Safety net: retry once with the more complex optional stages disabled.
echo "vc exited abnormally; retrying with conservative settings" >&2
VC_PARAMS="phasing=0,calibrate=0,clip_candidates=0,fuzzy_indels=0" "$HERE/bin/vc" "$1" "$2" "$3" "$4"
