# Changelog

## 0.1.1 — development preview
- Decode external version messages as UTF-8 with escaped invalid bytes, avoiding preflight failures on non-UTF-8 tool output.
- Add a regression test using an executable emitting a non-UTF-8 byte. Server synthetic real-tool integration subsequently passed; see docs/VALIDATION.md.

## 0.1.0 — development preview
- Independent preflight for sample sheets, FASTA, paired FASTQ and SHA-256.
- fastp / BWA-MEM / SAMtools / BCFtools pipeline for uniform diploid WGS.
- Joint variant calling, normalization, simple QUAL annotation, indexed PASS subset.
- Per-sample QC, command logs, execution summary and HTML report.
- Deterministic synthetic truth fixture, verification script, unit tests and CI configuration.
- Real-tool integration, public benchmark, performance assessment, authorship/license review pending.
