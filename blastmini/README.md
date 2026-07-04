# blastmini - Mini-BLAST Teaching Implementation

[Python 3.7+](https://python.org) | [MIT License](LICENSE) | Tests: 11/11 passing

A simplified **seed-and-extend** sequence search tool that implements the core heuristic ideas behind the BLAST (Basic Local Alignment Search Tool) algorithm. Designed for teaching bioinformatics algorithms.

---

## Overview

BLAST is one of the most widely used tools in bioinformatics for comparing biological sequences. It uses a heuristic seed-and-extend strategy to find regions of local similarity between a query sequence and a database of subject sequences, trading exact optimality for dramatic speed gains.

blastmini implements this core idea in a simplified, transparent Python package:

1. Build a **hash-based k-mer index** over the database
2. Extract k-mers from the query and **search for matching seeds** in the index (both strands)
3. **Extend matching seeds** using an X-dropoff algorithm (ungapped)
4. **Score and rank** hits, reporting the top results

---

## Features

- Hash-based k-mer index using Python dict
- Dual-strand search (forward + reverse complement)
- X-dropoff ungapped extension with configurable threshold
- Seed clustering to reduce redundant hits
- Index caching to JSON for reuse across runs
- Optional Smith-Waterman exact alignment (educational)
- Multiple output formats: TSV, CSV, JSON
- Transparent .gz FASTA file support
- Command-line interface via installed package

---

## Project Structure

`
blastmini/
  blastmini/               Python package (9 modules)
    __init__.py            Module exports
    blastmini.py           CLI entry point + main pipeline
    models.py              Data classes (SequenceRecord, Hit, AlignmentConfig)
    parser.py              FASTA parser (supports .gz)
    index.py               k-mer hash index builder
    search.py              Seed search and clustering
    extend.py              X-drop extension + Smith-Waterman
    score.py               Hit scoring and sorting
    statistics.py          E-value / p-value estimation
    output.py              TSV/CSV/JSON output
  tests/                   Test suite (11 pytest tests)
  data/database/           Reference genome FASTA files
  setup.py                 Package installation
  README.md                This file
  report.md                Project report
`

---

## Installation

Requirements: Python 3.7+ (no external dependencies)

`ash
git clone https://github.com/your-username/blastmini.git
cd blastmini
pip install -e .
`

Verify: `blastmini --help`

Run tests: `python -m pytest tests/ -v`

---

## Quick Start

Using the synthetic test data:

`ash
blastmini --query tests/tests_query.fasta --db tests/test_db.fasta --out result.tsv
`

---

## Usage

`
blastmini --query QUERY --db DB [--k K] [--out OUT] [--fmt FMT] [--sw] [--top N] [--no-cache]
`

### Examples

Basic search: `blastmini --query query.fasta --db data/database/Ecoli.fasta`

JSON output: `blastmini --query query.fasta --db data/database/Ecoli.fasta --fmt json --out hits.json`

Smith-Waterman: `blastmini --query query.fasta --db tests/test_db.fasta --sw`

Top 5 results: `blastmini --query query.fasta --db data/database/Ecoli.fasta --top 5`

---

## Output Format (TSV)

Columns: query_id, subject_id, score, identity_percent, alignment_length, query_start, query_end, subject_start, subject_end, evalue, bit_score

---

## Comparison with Real BLAST

| Aspect | Real BLAST | blastmini |
|--------|------------|-----------|
| Sequence types | Nucleotide + Protein | Nucleotide only |
| Seed strategy | Two-hit rule | Single seed trigger |
| Extension | Gapped (allows indels) | Ungapped only |
| Gap penalties | Gap open + extend | Not implemented |
| Scoring matrices | BLOSUM/PAM or match/mismatch | Simple match=+5, mismatch=-4 |
| Statistical model | Karlin-Altschul theory | Empirical distribution |
| Seed merging | HSP merging on diagonal | Seed clustering (gap <= 2) |
| Strand handling | Both strands | Both strands via RC search |
| Index | MegaBLAST k-mer lookup | Python dict (hash table) |
| Speed | Optimized C++ | Python (suitable for teaching) |
| Remote search | NCBI BLAST server | Local database only |

---

## Test Results

**11/11 passing** (pytest, Python 3.14.6)

Tests cover: FASTA parsing, k-mer indexing, dual-strand seed search, X-drop extension, Smith-Waterman alignment, seed clustering, TSV/CSV/JSON output, and end-to-end pipeline integration.

Run with: `python -m pytest tests/ -v`

---

## Data Sources

- NCBI BLAST example datasets: https://ftp.ncbi.nlm.nih.gov/blast/db/example/
- RefSeq bacterial genomes: https://ftp.ncbi.nlm.nih.gov/refseq/release/bacteria/
- E. coli genome (NZ_LN874954.1): included in data/database/

---

## References

1. Altschul, S. F., et al. (1990). Basic local alignment search tool. J Mol Biol, 215(3), 403-410.
2. Altschul, S. F., et al. (1997). Gapped BLAST and PSI-BLAST. Nucleic Acids Res, 25(17), 3389-3402.
3. Camacho, C., et al. (2009). BLAST+: architecture and applications. BMC Bioinformatics, 10(1), 421.
4. Smith, T. F., & Waterman, M. S. (1981). Identification of common molecular subsequences. J Mol Biol, 147(1), 195-197.

---

## License

MIT License

## Contributors

gwx, xbt
