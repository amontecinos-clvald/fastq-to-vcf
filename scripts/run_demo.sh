#!/usr/bin/env bash
set -euo pipefail
HERE=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
if [[ $# != 1 ]]; then echo "Usage: $0 NEW_DEMO_DIRECTORY" >&2; exit 2; fi
OUT=$1
mkdir -- "$OUT"
python3 "$HERE/scripts/make_demo.py" "$OUT/data"
"$HERE/scripts/fastq-to-vcf" --reference "$OUT/data/reference.fa" --samples "$OUT/data/samples.tsv" --out "$OUT/run" --ploidy 2 --threads 2
python3 "$HERE/scripts/verify_demo.py" "$OUT/data" "$OUT/run" | tee "$OUT/demo_verification.txt"
