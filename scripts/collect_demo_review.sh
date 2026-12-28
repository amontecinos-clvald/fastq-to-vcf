#!/usr/bin/env bash
# Package only review material from a synthetic demo; never use on private data.
set -euo pipefail
if [[ $# != 2 ]]; then echo "Usage: $0 DEMO_DIRECTORY NEW_ARCHIVE.tar.gz" >&2; exit 2; fi
DEMO=$(realpath -- "$1")
ARCHIVE=$(realpath -m -- "$2")
[[ -d "$DEMO/data" && -f "$DEMO/data/truth.json" ]] || { echo 'Synthetic truth fixture missing' >&2; exit 2; }
[[ ! -e "$ARCHIVE" && ! -e "$ARCHIVE.sha256" ]] || { echo 'Archive or checksum exists' >&2; exit 2; }
# All paths relative to DEMO. No BAM, FASTQ, reference or full VCF included.
paths=(data/truth.json)
for p in demo_verification.txt run/summary.json run/report.html run/logs run/provenance/steps.jsonl run/provenance/commands.jsonl run/variants/sample_names.txt run/variants/normalized.count.txt run/variants/tagged.count.txt run/variants/pass.count.txt run/variants/pass.stats.txt; do
  [[ ! -e "$DEMO/$p" ]] || paths+=("$p")
done
shopt -s nullglob
for p in "$DEMO"/run/samples/*/{fastp.json,flagstat.txt,coverage.tsv,duplicate_metrics.txt,usable_alignments.txt}; do paths+=("${p#"$DEMO/"}"); done
# Extract genotype evidence only if successful and the executable is available.
TMP=$(mktemp -d); trap 'rm -rf -- "$TMP"' EXIT
mkdir "$TMP/review"
for p in "${paths[@]}"; do mkdir -p "$TMP/review/$(dirname -- "$p")"; cp -R -- "$DEMO/$p" "$TMP/review/$p"; done
if [[ -f "$DEMO/run/variants/pass.vcf.gz" ]] && command -v bcftools >/dev/null; then
  bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' "$DEMO/run/variants/pass.vcf.gz" > "$TMP/review/pass_genotypes.tsv" || rm -f "$TMP/review/pass_genotypes.tsv"
fi
tar -C "$TMP" -czf "$ARCHIVE" review
(cd -- "$(dirname -- "$ARCHIVE")" && sha256sum -- "$(basename -- "$ARCHIVE")" > "$(basename -- "$ARCHIVE").sha256")
printf '%s\n%s\n' "$ARCHIVE" "$ARCHIVE.sha256"
