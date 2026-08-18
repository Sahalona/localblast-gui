# LocalBLAST-GUI

[English](README.md) | [简体中文](README_zh.md)

> **Note**：This project is deprecated. Please use [BlastPrime](https://github.com/Sahalona/blastprime/) (https://github.com/Sahalona/blastprime/) instead.

LocalBLAST-GUI is a desktop application for local sequence alignment, visual BLAST result review, and primer design. It wraps NCBI BLAST+ tools in a Tkinter interface so private genomes, transcriptomes, scaffolds, and custom FASTA collections can be searched locally without uploading data to public services.

---

## Main Features

### 1. Build and Manage Local Databases

- **Custom BLAST databases**: Build nucleotide or protein databases directly from one or more FASTA files.
- **Project-local storage**: Databases created by the app are stored under the project `local_blast_dbs` directory by default and are kept out of git.
- **History management**: Recently used databases can be selected again from the GUI, and app-created database records can be removed from the history.

### 2. Run Local BLAST and Review Results

- **Automatic program selection**: The GUI can choose an appropriate BLAST program from the query type and database type, while still allowing manual overrides.
- **Name-only query lookup**: A FASTA header can reference a database entry directly, with optional `range=start-end` and `database=basename` parameters.
- **Interactive result tree**: Queries, subjects, and HSPs are grouped in a sortable tree view.
- **Graphical summary**: HSPs are shown as coordinate-aware bars with zooming, panning, and linked selection.
- **Raw output import**: Standard pairwise BLAST reports (`-outfmt 0`) can be loaded and visualized without rerunning BLAST.

### 3. Primer Analysis and Design

- **Primer metric report**: Short sequence / primer mode calculates GC content, Tm, 3' GC clamp, self-dimer risk, and BLAST-based specificity signals.
- **Primer design from selected HSPs**: After optional locus-mapping BLAST, the design template is limited to the selected HSP plus the requested in-subject flank length. It does not stitch across chromosomes, scaffolds, or adjacent database entries.
- **Primer design without locus mapping**: If no mapping BLAST is run, primers can be designed directly inside the input query sequence.
- **Optional specificity validation**: Specificity BLAST is enabled by default and can be disabled in the primer design dialog when only physical primer candidates are needed.
- **Diverse candidate selection**: The design algorithm balances primer quality with coordinate and product-length diversity, reducing near-duplicate primer pairs.

---

## NCBI BLAST+ Installation

The application requires NCBI BLAST+ to be available in your system `PATH`.

### Windows

1. Download the Windows installer from the [NCBI BLAST+ latest executables](https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/LATEST/) directory.
2. Install BLAST+. The default path is typically similar to `C:\Program Files\NCBI\blast-2.xx.x+\bin`.
3. Add the `bin` directory to the system `PATH`.
4. Open a new Command Prompt and verify:

```bash
blastn -version
```

### macOS

Install with Homebrew:

```bash
brew install blast
```

Then verify:

```bash
blastn -version
```

### Linux

Debian / Ubuntu:

```bash
sudo apt-get update && sudo apt-get install ncbi-blast+
```

Fedora:

```bash
sudo dnf install ncbi-blast+
```

Then verify:

```bash
blastn -version
```

---

## Run the Application

Use Python 3.7+:

```bash
python3 localblast-gui.py
```

Optional arguments:

- `--loglevel <LEVEL>`: Set the initial log level, such as `DEBUG`, `INFO`, `WARNING`, or `ERROR`.
- `--logfile <path>`: Write logs to a file.
- `--config <path>`: Use a custom configuration file instead of `local_blast_dbs/config.json`.

---

## Primer Design and Rust CLI Component

The core primer and sgRNA design algorithms (candidate generation, physical parameter filtering, coordinate clustering, and specificity checks) are implemented in an independent Rust command-line utility located under `primer_designer`. 

Before running the GUI, you must build the Rust component:

```bash
cd primer_designer
cargo build --release
```

### Rust CLI Usage

The `primer_designer` binary can be run standalone as a command-line tool with subcommands:
- `design`: Run the entire design process end-to-end, including physical checks, 3-round retry, BLAST specificity checks, and fallback logic.
- `design-candidates`: Generate candidates and select physical representatives (up to 3 per 30 bp window) for initial BLAST testing.
- `evaluate-batch1`: Process BLAST results for representatives, filter out high-risk off-targets, and identify yellow windows (with $\le 7$ off-targets) that require a 15 bp shift/retry.
- `finalize`: Finalize and sort the designed primers/sgRNAs.

Run `./target/release/primer_designer --help` for complete options and parameter details.

### Specificity & Slide/Retry Logic

- **High-Risk Off-Targets**: An off-target alignment is considered high-risk if its effective match length $L_{eff}$ (alignment length minus 3 bp for each mismatch/gap) is greater than or equal to $10 + 2k$ bp, where $k$ is the alignment offset from the 3' end.
- **3-Round Sliding Retry**: During the unified `design` subcommand, if no successful primers/sgRNAs are found, the design window is slid to the right by 10 bp and retried. This process repeats up to twice (3 rounds total).
- **Fallback Profile Search**: If all 3 rounds fail, the tool performs a comprehensive analysis of all off-target alignments. It calculates the off-target hit density profile across the sequence, locates the region with the minimum off-target hit count, and attempts to design primers locally in that specific region.

