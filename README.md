# Algorithm Pattern Modification for Ancient DNA

**Streaming genome-pattern search with deamination-aware matching, CpG analysis, and a local research console**

[![Python](https://img.shields.io/badge/Python-3.10+-3776AB.svg)](https://www.python.org/)

**Repository:** [arefin95f/Algorithm-Pattern-Modification](https://github.com/arefin95f/Algorithm-Pattern-Modification)

This project implements a memory-bounded genome search engine for FASTA and compressed FASTA files. It is designed for DNA, RNA, and protein sequences and includes deamination-aware matching for ancient-DNA damage patterns, CpG methylation reporting, FASTA quality summaries, a local browser console, and optional comparison with NCBI BLAST+.

## Screenshots

### Local Research Console

<p align="center">
  <img src="research_output/performance_comparison.png" alt="DNA pattern search performance comparison" width="49%">
  <img src="research_output/scalability.png" alt="Search scalability by DNA length" width="49%">
</p>

### Ancient-DNA Analysis

<p align="center">
  <img src="research_output/methylation_landscape.png" alt="Ancient DNA methylation landscape" width="49%">
  <img src="research_output/speedup_heatmap.png" alt="Search strategy speedup heatmap" width="49%">
</p>

## Key Features

- Streaming FASTA and `.gz` FASTA processing
- Fixed-memory sliding windows independent of file size
- Exact motif search across DNA, RNA, and protein alphabets
- Reverse-strand matching
- Ancient-DNA deamination matching
- C-to-T and G-to-A mismatch-only damage handling
- CpG and observed methylation reporting
- Seed-and-extension plans for bounded-variant searches
- Compositional, terminal-deamination, and adapter warnings
- CSV hit export and JSON session manifests
- Local HTTP console for interactive research jobs
- Optional NCBI BLAST+ correctness and performance comparison
- Gzip support and duplicate/invalid FASTA handling

## How Matching Works

The exact mode requires every motif base to match.

The damage mode accepts substitutions only when they follow the C-to-T or G-to-A ancient-DNA deamination directions:

```text
Reference C -> Observed T
Reference G -> Observed A
```

Each result includes a match score, match kind, observed sequence, strand, record, and position. All match decisions are evidence-based: the engine does not infer methylation that is not represented in the sequence.

FASTA records are kept separate. A motif cannot span one FASTA record and continue into another.

## Search Engine

`code/genome_engine.py` provides the core implementation.

Important classes and functions include:

- `FastaStreamer` - streams FASTA records without loading the complete file
- `search_fasta()` - runs exact or deamination-aware searches
- `inspect_fasta()` - checks format, size, gzip status, and record estimates
- `alignment_class()` - used by BLAST comparison to classify substitutions
- `normalize_patterns()` - validates and normalizes user-provided motifs

The engine uses overlapping windows and a fixed file chunk size. Memory use is bounded by the configured window and chunk sizes instead of the complete genome.

## Ancient-DNA Reporting

The engine reports:

- CpG positions around each match
- Observed C bases at CpG cytosines
- Terminal C or G enrichment
- Match enrichment against a compositional null
- Adapter and library warnings
- Record and base-level hit positions

The implementation distinguishes exact matches, deamination matches, and forbidden substitutions. Forbidden substitutions are excluded from damage matches.

## BLAST+ Comparison

`code/blast_compare.py` compares the scanner against locally installed NCBI BLAST+ tools.

The comparison:

- Uses tuned short-sequence settings for exact and damage searches
- Runs a default BLAST configuration for comparison
- Separates exact misses, extra accepts, and illegal substitutions
- Checks reverse-strand coordinates
- Supports DNA, RNA, and protein comparison
- Handles duplicate FASTA identifiers

BLAST+ is optional. The engine and test suite do not require it.

## Generated Research Results

The repository includes generated benchmark artifacts:

| Artifact | Description |
| --- | --- |
| `performance_comparison.png` | Search-time comparison across DNA patterns |
| `scalability.png` | Runtime scaling by DNA sequence length |
| `speedup_heatmap.png` | Per-pattern speed comparison |
| `methylation_landscape.png` | CpG density and methylation-style research view |
| `experiment_results.csv` | Experimental benchmark measurements |
| `analysis_summary.json` | Biological validation and dataset summary |
| `blast_comparison.csv` | Pattern-level BLAST comparison |

These files are generated research outputs. CV descriptions should distinguish benchmark observations from independent biological validation.

## Repository Structure

```text
code/
  genome_engine.py       Streaming scanner and FASTA contracts
  research_machine.py    Local HTTP and browser research console
  blast_compare.py       Optional NCBI BLAST+ comparison
  test_engine.py         Core scanner test suite
  test_blast_compare.py  BLAST+ comparison tests
dna_files/               Downloaded or local sequence inputs
research_output/         Benchmarks, plots, CSV files, and reports
paper/                   Research or report material
```

## Requirements

- Python 3.10 or newer
- NumPy
- SciPy
- Matplotlib
- Seaborn
- Optional: NCBI BLAST+ for head-to-head comparison

The repository's `.venv` directory is environment-specific and should not be committed. Recreate the environment locally.

## Local Setup

```powershell
cd C:\Users\Arsep95F\Desktop\aDNA

python -m venv .venv
.venv\Scripts\Activate.ps1
python -m pip install numpy scipy matplotlib seaborn
```

## Run the Test Suite

```powershell
cd C:\Users\Arsep95F\Desktop\aDNA\code
python test_engine.py
python test_blast_compare.py
```

The core suite contains streaming, boundary, overlap, gzip, reverse-strand, deamination, and composition tests.

## Launch the Research Console

```powershell
cd C:\Users\Arsep95F\Desktop\aDNA\code
python research_machine.py
```

Open `http://127.0.0.1:8765` in a browser. The console accepts:

- A local FASTA or `.gz` FASTA path
- DNA, RNA, or protein mode
- Exact or deamination-aware mode
- One or more motif patterns
- Reverse-strand search
- CSV result export

## Example Python Usage

```python
from genome_engine import search_fasta

result = search_fasta(
    "dna_files/example.fasta",
    ["CGATCG"],
    mode="damage",
    max_subs=2,
    both_strands=True,
)

print(result.hits_total)
print(result.as_dict())
```

## Example CLI Search

```powershell
cd C:\Users\Arsep95F\Desktop\aDNA\code
python genome_engine.py --help
```

## Performance and Validation

The current benchmark dataset includes:

- 43,831 FASTA sequences
- 3,988,621 total bases
- 91 bases per sequence
- 287,371 CpG sites
- 52.12 percent GC content

The core scanner test suite passes 16 tests.

> Runtime, speedup, and biological-signature values come from this project's generated benchmark environment. Re-run the benchmark on your hardware and data before publishing them as universal claims.

## CV Highlights

- Implemented a bounded-memory streaming genome scanner for multi-gigabyte FASTA workflows
- Built exact and ancient-DNA damage-aware motif matching
- Added DNA/RNA/protein support, reverse-strand search, gzip handling, and FASTA record boundaries
- Implemented seed-and-extension search planning for bounded variant matching
- Added CpG, methylation-observation, compositional-null, and terminal-deamination reporting
- Built a local HTTP research console with background jobs and downloadable results
- Integrated optional NCBI BLAST+ comparisons for correctness testing
- Produced benchmark plots, scalability analysis, JSON manifests, CSV exports, and test coverage
