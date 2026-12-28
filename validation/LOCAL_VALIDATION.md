> Historical local validation prior to the server run. See [current server validation](../docs/VALIDATION.md). Raw local logs are not included in this publication candidate.

# Local validation — v0.1.0

- Python unit tests: 26 passed (see `unit_tests.log`).
- Shell entry points: syntax checked with `bash -n`.
- Synthetic fixture: two samples, 431 pairs per sample; reference 2,400 bases; planted toy_chr:1201 T>A; REF 0/0, ALT 1/1. Structural validation passed in unit tests.
- Dry-run: 36 command stages generated; no output directory created.
- Real run: stopped at dependency preflight with exit code 2 because `fastp` was absent. BWA, SAMtools and BCFtools were also not installed locally. No mapping or variant calls were executed; no integration results are claimed.
- Conda solving, CI, and real bioinformatics integration remain pending.
