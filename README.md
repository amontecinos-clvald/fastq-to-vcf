# FASTQ to VCF

## Demonstrated results

862 read pairs across two samples; planted SNP toy_chr:1201 T>A; REF 0/0, ALT 1/1; zero unexpected PASS variants.

**[Browse actual demonstration outputs](evidence/README.md)** · [Technical validation](docs/VALIDATION.md) · [Source code and examples](#quick-start)


> **Development preview — v0.1.1.** Server validation: 27/27 unit tests passed. End-to-end synthetic integration passed with fastp 1.0.1, BWA 0.7.19-r1273, SAMtools 1.22.1 and BCFtools 1.20. One planted SNP and both homozygous diploid genotypes recovered; no unexpected PASS variants. Heterozygotes, indels, public benchmark and scale not validated. See [validation evidence](docs/VALIDATION.md).


**Reference-based paired-end whole-genome resequencing workflow**

Version 0.1.1 — development preview. Unit tests and a deterministic real-tool synthetic integration passed on the research server; broader benchmarking remains pending.

This command-line workflow converts paired-end Illumina genomic DNA reads and an existing reference assembly into duplicate-marked, coordinate-sorted and indexed BAMs, QC reports, and jointly called, normalized, indexed SNP/indel VCFs. It automates a conventional research workflow; it does not implement a novel aligner or variant caller.

## Scope

- One paired-end library per sample (one R1 and R2 FASTQ or FASTQ.gz), Phred+33; files must contain standard four-line FASTQ records. Pre-merge lane files appropriately before use.
- All analyzed loci and samples must be diploid. Exclude sex-linked regions with different ploidy, organellar sequences, haploid and polyploid genomes from the supplied reference. No mixed ploidy support, RNA-seq, long reads, metagenomes, clinical interpretation, structural variant calling, or de novo assembly.
- Uncompressed DNA FASTA reference with unique simple contig IDs. Provide an appropriate reference and read data; it is copied into the output, never indexed in place.
- Outputs contain variant sites only; absence of a site is not proof of homozygous reference or callability. Do not use for unbiased diversity/dXY or related estimators without separately constructing callable sites and suitable invariant-site data.

## Workflow

```
FASTQ + reference + sample sheet
    | preflight: format, paired names/counts, SHA-256
    v
fastp -> read QC reports
    v
BWA-MEM -> name sort -> fixmate -> coordinate sort -> markdup
    | indexed BAM, flagstat, per-contig coverage, duplicate metrics
    v
BCFtools mpileup -> joint call (explicit uniform diploidy)
    v
raw.bcf -> normalize -> sort -> site QUAL tag -> PASS-only VCF
    | normalized, tagged and PASS VCF + CSI indexes, stats
    v
HTML report + JSON summary + commands, logs and input hashes
```

## Installation (Linux, x86-64 recommended)

Python 3.10+ for the orchestrator. Install the bioinformatics dependencies via the supplied version-pinned Conda specification (top-level packages pinned; not a fully locked environment):

```bash
conda env create -f environment.yml
conda activate fastq-to-vcf
bash scripts/fastq-to-vcf --version
python3 -m unittest discover -s tests -v
```

Alternative: use installed `fastp`, `bwa`, `samtools`, `bcftools` matching the environment. The pipeline records actual versions and fails if a required executable is absent. Compatibility with other versions is not guaranteed.

## Quick start: synthetic integration test

```bash
bash scripts/run_demo.sh "$HOME/P02_demo_$(date +%Y%m%d_%H%M%S)"
```

This generates a 2,400 bp synthetic chromosome with two diploid samples (431 read pairs each), one known homozygous alternate SNP in ALT and reference genotype in REF. It runs the real tools and asserts the SNP and both genotypes, CSI existence and exactly one PASS record. No data are downloaded. The expected final line is `DEMO PASS: planted SNP recovered, both diploid genotypes correct, no unexpected PASS variants`. This is an expectation, not a recorded local integration result. A single toy SNP is not a sensitivity/specificity benchmark or a test of indel accuracy.

### Dry-run, no bioinformatics tools required

```bash
python3 scripts/make_demo.py /tmp/p02_demo_data
bash scripts/fastq-to-vcf --reference /tmp/p02_demo_data/reference.fa \
  --samples /tmp/p02_demo_data/samples.tsv --out /tmp/p02_demo_run \
  --ploidy 2 --threads 2 --plan > planned_commands.json
```

`--plan` verifies sample sheet/path structure and prints the argument vectors, not full FASTQ/FASTA validation, dependency checks, or biological results. It creates no output directory.

## Real data

Create a tab-separated file with the exact header (paths can be absolute or relative to the sheet):

```tsv
sample_id	read1	read2
sample01	reads/sample01_R1.fastq.gz	reads/sample01_R2.fastq.gz
sample02	reads/sample02_R1.fastq.gz	reads/sample02_R2.fastq.gz
```

```bash
bash scripts/fastq-to-vcf \
  --reference reference.fa --samples samples.tsv \
  --out "$HOME/P02_run_$(date +%Y%m%d_%H%M%S)" \
  --ploidy 2 --threads 8 --sort-memory-mb 256 \
  --min-mapq 20 --min-baseq 20 --max-depth 1000 --min-qual 30
```

Run the data intake/validator (P01, separate repository) before P02 when original checksums and richer inventory metadata need verification. P02 contains its own preflight so no P01 installation is required. P02 computes hashes but does not compare against a provider manifest.

## Parameters and interpretation

| Parameter | Default | Meaning |
|---|---|---|
| `--ploidy` | required 2 | explicit uniform diploid model |
| `--threads` | 4 | approximate worker budget; samples run sequentially, 2–64 |
| `--sort-memory-mb` | 256 | approximate RAM per SAMtools sort thread, not total RAM cap |
| `--min-read-length` | 50 | fastp retained read minimum |
| `--min-mapq` | 20 | min mapping quality in coverage and pileup |
| `--min-baseq` | 20 | min base quality in coverage and pileup |
| `--max-depth` | 1000 | pileup depth limit per input file, not a variant depth filter |
| `--min-qual` | 30 | site-level QUAL filter; missing QUAL fails |

fastp uses paired adapter detection and default base-quality filtering, disables automatic poly-G trimming and duplication-rate estimation (BAM duplicates marked instead). Platform-specific adapter/poly-G policies need review. BWA-MEM sets a unique read group per sample. SAMtools fixmate `-m` operates on name-sorted BAM; markdup uses coordinate-sorted BAM. Duplicate, supplementary, secondary, QC-fail and unmapped reads are excluded from coverage and pileup (flag mask 3844). Pileup retains FORMAT/DP, AD and calling requests GQ; no genotype filtering is performed. Coverage is diagnostic and does not establish callable sites; its overlap/orphan/depth behavior can differ from pileup.

The site filter is a **demonstration baseline**, not a general recommendation. Adjust parameters with real QC, species/reference characteristics, library preparation, coverage, allele balance and validated objectives. `pass.vcf.gz` does not imply all genotypes pass quality checks. No per-genotype DP/GQ/allele balance masking, missingness, MAF, HWE, LD, mappability or repeat masks are applied. Multiallelic records remain intact; counts are records, not alleles. Indel/SNP calls require independent validation before downstream use. More sophisticated filtering belongs in P03.

## Outputs

```
run/
  reference/reference.fa (+ BWA and FASTA indexes)
  samples/<sample>/aligned.bam, aligned.bam.csi
  samples/<sample>/fastp.html, fastp.json, flagstat.txt
  samples/<sample>/coverage.tsv, duplicate_metrics.txt, usable_alignments.txt
  variants/raw.bcf
  variants/normalized.vcf.gz, tagged.vcf.gz, pass.vcf.gz (+ CSI)
  variants/*.stats.txt, *.count.txt, sample_names.txt
  provenance/inputs.json, ploidy.txt, bam_paths.txt
  provenance/commands.jsonl, steps.jsonl
  logs/*.log
  summary.json, report.html
```

Output directory must be new. No resume/overwrite in v0.1.0. On success intermediate BAMs and cleaned reads are removed to save disk; retained BAMs are duplicate-marked, not deduplicated. On failure, intermediates and logs are retained for debugging. Exit 0 = completed (possibly with warning for zero PASS variants); 2 = invalid configuration or failure. A failure after creating the run directory produces a FAIL report when writable; argument/path errors before creation may only print stderr. Partial outputs must not be delivered as final results.

Input hashing and validation involve separate sequential passes; plan storage and shared I/O. BWA indexing, sorting, fastp and joint pileup have additional memory/thread overhead; thread setting is not a scheduler-enforced CPU or RAM limit. This version runs samples serially, is not SLURM-aware and has no sharding or benchmarking on large cohorts. Keep input files immutable during execution. Reports/logs contain local paths and sample IDs; do not publish them without review.

## Testing and release gate

Unit tests use Python's standard library. CI runs unit tests and the synthetic integration test using a Conda environment. CI configuration is supplied, but has not been run on GitHub. Before production use: test an independently characterized public small dataset including heterozygotes and indels, validate output indexes and genotype quality, benchmark resource usage, review sample/reference compatibility, resolve authorship and licensing. No clinical use or commercial performance claims are warranted at this stage.

## References and upstream software

- fastp: https://github.com/OpenGene/fastp
- BWA: https://github.com/lh3/bwa
- SAMtools fixmate: https://www.htslib.org/doc/samtools-fixmate.html
- SAMtools markdup: https://www.htslib.org/doc/samtools-markdup.html
- BCFtools variant calling: https://samtools.github.io/bcftools/howtos/variant-calling.html
- BCFtools manual: https://samtools.github.io/bcftools/bcftools.html

See `docs/PROVENANCE.md` and `CONTRIBUTORS.md`. No license assigned; do not distribute publicly until authorization is confirmed.

### Collect a demo review package

For a synthetic demo only, including failed runs, package small diagnostic files (not raw reads, BAMs or full VCF):

```bash
bash scripts/collect_demo_review.sh /path/to/demo "$HOME/P02_demo_review.tar.gz"
```

Review logs for sensitive paths before sharing. Keep the archive and its SHA-256 file together.
