# Demonstration results — P02

**Observed result:** 862 read pairs across two samples; planted SNP toy_chr:1201 T>A; REF 0/0, ALT 1/1; zero unexpected PASS variants.

**Validation:** 27/27 unit tests passed on a Linux research server, 8 December 2026.

**Scope:** End-to-end synthetic integration passed with fastp 1.0.1, BWA 0.7.19-r1273, SAMtools 1.22.1 and BCFtools 1.20. One planted SNP and both homozygous diploid genotypes recovered; no unexpected PASS variants. Heterozygotes, indels, public benchmark and scale not validated.

## Output files

- [ALT/coverage.tsv](ALT/coverage.tsv)
- [ALT/fastp.json](ALT/fastp.json)
- [ALT/flagstat.txt](ALT/flagstat.txt)
- [REF/coverage.tsv](REF/coverage.tsv)
- [REF/fastp.json](REF/fastp.json)
- [REF/flagstat.txt](REF/flagstat.txt)
- [demo_verification.txt](demo_verification.txt)
- [pass.count.txt](pass.count.txt)
- [pass.stats.txt](pass.stats.txt)
- [pass_genotypes.tsv](pass_genotypes.tsv)
- [report.html](report.html)
- [summary.json](summary.json)
- [truth.json](truth.json)

These are selected outputs of the synthetic demonstration, not unpublished biological results. Internal paths have been replaced with `PORTFOLIO_ROOT/` where present. The outputs are a curated public evidence snapshot, not the original full execution archive. Download HTML to view in a browser; tabular and sequence files can be inspected directly on GitHub. See the repository README for reproduction commands.
