# Validation evidence

Development preview v0.1.1.

## Server validation — 8 December 2026

- Unit tests: **27/27 passed** (Linux research computing environment).
- End-to-end synthetic integration passed with fastp 1.0.1, BWA 0.7.19-r1273, SAMtools 1.22.1 and BCFtools 1.20. One planted SNP and both homozygous diploid genotypes recovered; no unexpected PASS variants. Heterozygotes, indels, public benchmark and scale not validated.
- CI configuration is included; no hosted GitHub Actions run has been verified.
- Not a production or clinical validation; no performance guarantee.

This summary is based on the returned server test and demonstration logs. Raw logs containing internal filesystem paths are excluded from the release candidate.
